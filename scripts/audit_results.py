"""Recompute scores directly from published IDs and per-window weights; audit the blind draws."""

import csv
import gzip
import hashlib
import json
from collections import defaultdict
from datetime import datetime, timedelta

import numpy as np

from common import (
    DESIGN,
    POPULATION_DIR,
    ANALYSIS_DIR,
    read_csv,
    save_json,
    verify_manifest,
)

METHODS = ("random", "farthest")


def require(value, message):
    if not value:
        raise ValueError(message)


def main():
    cfg = json.loads(DESIGN.read_text())
    feature = ANALYSIS_DIR / "features"
    selection = ANALYSIS_DIR / "selection"
    scores = ANALYSIS_DIR / "scores"
    meta = json.loads((scores / "metadata.json").read_text())
    seeds, codes, scopes = meta["seeds"], meta["species"], meta["scopes"]
    require(seeds == cfg["seeds"] and len(set(seeds)) == 100, "Seed identity")
    ix = read_csv(feature / "window_index.csv")
    blind = read_csv(POPULATION_DIR / "blind/windows.csv")
    recs = {
        r["recording_id"]: r for r in read_csv(POPULATION_DIR / "blind/recordings.csv")
    }
    for idx, (r, w) in enumerate(zip(ix, blind, strict=True)):
        rec = recs[w["recording_id"]]
        start = datetime.fromisoformat(
            rec["local_date"] + " " + rec["local_time"]
        ) + timedelta(seconds=int(w["start_s"]))
        require(
            (
                int(r["index"]),
                r["window_id"],
                r["recording_id"],
                r["site"],
                r["local_date"],
                int(r["time_bin"]),
            )
            == (
                idx,
                w["window_id"],
                w["recording_id"],
                rec["site"],
                rec["local_date"],
                start.hour // cfg["hour_bin_width"],
            ),
            "Population ID, block or stratum",
        )
    sites = np.array([r["site"] for r in ix])
    days = np.array([r["local_date"] for r in ix])
    bins = np.array([int(r["time_bin"]) for r in ix])
    X = np.load(feature / "features.npy").astype(np.float64)
    Y_by_id = {
        r["window_id"]: [int(r[k]) for k in codes]
        for r in read_csv(POPULATION_DIR / "reference/window_labels.csv")
    }
    Y = np.array([Y_by_id[w["window_id"]] for w in blind], dtype=np.uint8)
    frozen = read_csv(scores / "frozen_species_groups.csv")
    fullcounts = Y.sum(axis=0)
    cut = np.quantile(fullcounts[fullcounts > 0], 0.25)
    expected_groups = np.where(
        fullcounts == 0, "absent", np.where(fullcounts <= cut, "rare", "common")
    )
    require(
        [r["group"] for r in frozen] == list(expected_groups), "Frozen group labels"
    )
    strata = defaultdict(list)
    for row in read_csv(selection / "quotas.csv"):
        strata[row["scenario"]].append(row)
    observed_metrics = {}
    with gzip.open(scores / "draw_metrics.csv.gz", "rt") as f:
        for row in csv.DictReader(f):
            key = row["scenario"], row["scope"], row["method"], int(row["seed"])
            require(key not in observed_metrics, "Duplicate score")
            observed_metrics[key] = row
    contrast_rows = {
        (r["scenario"], r["scope"]): r
        for r in read_csv(scores / "paired_contrasts.csv")
    }
    primary = {}
    zero_expected = set()
    selected_count = draw_count = cell_count = fps_steps = rng_draws = 0
    worst = 0.0
    scenarios = read_csv(selection / "scenarios.csv")
    expected_blocks = {(r["site"], r["local_date"]) for r in recs.values()}
    require(
        expected_blocks
        == {(r["drop_site"], r["drop_date"]) for r in scenarios if r["drop_site"]},
        "Incomplete leave-one-day-out series",
    )
    for sc in scenarios:
        name = sc["scenario"]
        keep = ~((sites == sc["drop_site"]) & (days == sc["drop_date"]))
        n, k = int(keep.sum()), int(keep.sum()) // 10
        require(int(sc["N"]) == n and int(sc["K"]) == k, "Scenario budget")
        if sc["status"] != "ok":
            raise ValueError(f"Unassessed exceptional scenario {name}")
        with np.load(selection / "draws" / (name + ".npz")) as z:
            draws = [z[m] for m in METHODS]
        with np.load(scores / "draw_estimates" / (name + ".npz")) as z:
            saved, detected, counts, den, ks = [
                z[a] for a in ("estimated", "detected", "reference_counts", "N", "K")
            ]
        quota_rows = strata[name]
        sizes = np.array([int(r["N_h"]) for r in quota_rows])
        hq = sizes * k // n
        order = sorted(
            range(len(sizes)),
            key=lambda h: (
                -int(sizes[h] * k % n),
                quota_rows[h]["site"],
                int(quota_rows[h]["bins"].split(",")[0]),
            ),
        )
        for h in order[: int(k - hq.sum())]:
            hq[h] += 1
        require(
            np.array_equal(hq, [int(r["n_h"]) for r in quota_rows]), "Hamilton quotas"
        )
        tag = np.full(len(ix), -1)
        weights = np.zeros(len(ix))
        off = 0
        for h, r in enumerate(quota_rows):
            group = list(map(int, r["bins"].split(",")))
            idx = np.where(keep & (sites == r["site"]) & np.isin(bins, group))[0]
            q = int(hq[h])
            require(
                q > 0 and len(idx) == sizes[h] and np.all(tag[idx] == -1),
                "Empty or overlapping strata",
            )
            tag[idx] = h
            weights[idx] = len(idx) / q
            for mi, a in enumerate(draws):
                require(
                    a.shape == (len(seeds), k) and np.all((a >= 0) & (a < len(ix))),
                    "Draw shape/range",
                )
                require(np.all(tag[a[:, off : off + q]] == h), "Draw in wrong stratum")
            for j, seed in enumerate(seeds):
                entropy = int.from_bytes(
                    hashlib.sha256(f"{seed}|{r['site']}|{r['bins']}".encode()).digest()[
                        :16
                    ],
                    "little",
                )
                expected = idx[
                    np.random.Generator(np.random.PCG64(entropy)).permutation(len(idx))[
                        :q
                    ]
                ]
                require(
                    np.array_equal(expected, draws[0][j, off : off + q])
                    and expected[0] == draws[1][j, off],
                    "RNG replay",
                )
                rng_draws += 1
                if j == 0 or (name == "full" and j == len(seeds) - 1):
                    # Direct coordinate differences, independent of the selector's cdist matrix.
                    depth = q if name == "full" else min(q, 3)
                    nearest = np.full(len(idx), np.inf)
                    pos = np.searchsorted(idx, expected[0])
                    feats = X[idx]
                    for t in range(1, depth):
                        dif = feats - feats[pos]
                        nearest = np.minimum(nearest, (dif * dif).sum(axis=1))
                        nearest[pos] = -np.inf
                        pos = int(np.argmax(nearest))
                        require(
                            idx[pos] == draws[1][j, off + t],
                            "Geometric farthest-point replay",
                        )
                        fps_steps += 1
            off += q
        require(
            off == k and np.array_equal(tag >= 0, keep), "Retained strata partition"
        )
        for mi, a in enumerate(draws):
            require(np.all(np.diff(np.sort(a, axis=1), axis=1) > 0), "Duplicate draw")
            draw_count += len(a)
            selected_count += a.size
            for si, scope in enumerate(scopes):
                population = keep if scope == "archive" else keep & (sites == scope)
                use = population[a]
                expected_counts = Y[population].sum(axis=0)
                require(
                    all(use.sum(axis=1) == ks[si])
                    and expected_counts.tolist() == counts[si].tolist()
                    and population.sum() == den[si],
                    "Scope totals",
                )
                ys = Y[a]
                obs_weights = weights[a] * use
                est = np.einsum("ij,ijc->ic", obs_weights, ys, dtype=np.float64) / int(
                    population.sum()
                )
                found = np.einsum("ij,ijc->ic", use, ys, dtype=np.int32) > 0
                actual = np.max(np.abs(est - saved[si, mi]))
                worst = max(worst, float(actual))
                require(
                    actual < 5e-13 and np.array_equal(found, detected[si, mi]),
                    "Recomputed species scores disagree",
                )
                true = expected_counts / population.sum()
                errors = est - true
                disc = found.sum(axis=1)
                mae = np.abs(errors).mean(axis=1)
                primary[name, scope, METHODS[mi]] = (disc, mae)
                array = [
                    observed_metrics.pop((name, scope, METHODS[mi], seed))
                    for seed in seeds
                ]
                require(
                    [int(v["discovered"]) for v in array] == disc.tolist()
                    and np.allclose(
                        [float(v["MAE"]) for v in array], mae, atol=5e-13, rtol=0
                    ),
                    "Per-draw primary metrics",
                )
                for label in ("rare", "common"):
                    for which, mask in [
                        ("signed", expected_groups == label),
                        ("relative", (expected_groups == label) & (true > 0)),
                    ]:
                        values = [v[label + "_median_" + which] for v in array]
                        if mask.any():
                            vals = errors[:, mask]
                            if which == "relative":
                                vals = vals / true[mask]
                            require(
                                np.allclose(
                                    np.median(vals, axis=1),
                                    np.array(values, float),
                                    atol=1e-10,
                                    rtol=1e-11,
                                ),
                                "Group medians",
                            )
                        else:
                            require(
                                all(v == "" for v in values), "Undefined group median"
                            )
                for s in np.flatnonzero(expected_counts == 0):
                    require(
                        np.all(est[:, s] == 0), "Positive estimate for absent species"
                    )
                    zero_expected.add((name, scope, METHODS[mi], codes[s]))
                cell_count += est.size
    for (scenario, scope), r in contrast_rows.items():
        a, b = [primary[scenario, scope, m] for m in METHODS]
        for i, metric in enumerate(["species", "MAE"]):
            delta = b[i] - a[i]
            require(
                abs(a[i].mean() - float(r["random_" + metric])) < 5e-13
                and abs(b[i].mean() - float(r["farthest_" + metric])) < 5e-13,
                "Mean method score",
            )
            mean = delta.mean()
            half = (
                meta["paired_mean_t_critical"] * delta.std(ddof=1) / np.sqrt(len(delta))
            )
            expected = [
                mean,
                *np.percentile(delta, [2.5, 97.5]),
                mean - half,
                mean + half,
            ]
            require(
                np.allclose(
                    [
                        float(r[metric + "_" + tag])
                        for tag in ["delta", "q025", "q975", "mean_mc_lo", "mean_mc_hi"]
                    ],
                    expected,
                    rtol=0,
                    atol=5e-13,
                ),
                "Paired contrasts and intervals",
            )
    require(len(primary) == 2 * len(contrast_rows), "Missing contrast row")
    drops = [s["scenario"] for s in scenarios if s["drop_site"]]
    ranges = read_csv(scores / "sensitivity_by_seed.csv")
    require([int(r["seed"]) for r in ranges] == seeds, "Sensitivity seeds")
    for i, metric in enumerate(["species", "MAE"]):
        delta = np.stack(
            [
                primary[s, "archive", "farthest"][i]
                - primary[s, "archive", "random"][i]
                for s in drops
            ]
        )
        for key, values in [("min", delta.min(axis=0)), ("max", delta.max(axis=0))]:
            require(
                np.allclose(
                    [float(r[key + "_" + metric + "_delta"]) for r in ranges],
                    values,
                    atol=5e-13,
                    rtol=0,
                ),
                "Sensitivity by seed",
            )
    with gzip.open(scores / "species_statistics.csv.gz", "rt") as stream:
        nrows = 0
        for r in csv.DictReader(stream):
            nrows += 1
            zero = r["positive_windows"] == "0"
            require(
                (not r["mean_relative_error"]) == zero
                and (not r["median_relative_error"]) == zero,
                "Relative errors must be defined exactly when the reference is positive",
            )
    require(nrows == len(primary) * len(codes), "Per-species aggregate coverage")
    require(not observed_metrics, "Unreconciled primary metrics")
    with gzip.open(scores / "zero_reference.csv.gz", "rt") as f:
        zrows = list(csv.DictReader(f))
    require(
        len(zrows) == len(zero_expected)
        and {(r["scenario"], r["scope"], r["method"], r["species"]) for r in zrows}
        == zero_expected,
        "Zero-reference listing",
    )
    require(
        all(
            all(
                float(r[f]) == 0
                for f in [
                    "mean_estimate",
                    "max_estimate",
                    "mean_absolute_error",
                    "max_absolute_error",
                ]
            )
            for r in zrows
        ),
        "Zero-reference errors",
    )
    for path in [feature, selection, scores]:
        verify_manifest(path / "SHA256SUMS")
    info = {
        "populations": len(scenarios),
        "site_days": len(expected_blocks),
        "paired_draws": draw_count // 2,
        "method_draws": draw_count,
        "selected_id_appearances": selected_count,
        "species_estimates_recomputed": cell_count,
        "maximum_absolute_recomputation_difference": worst,
        "tolerance": 5e-13,
        "paired_contrasts_recomputed": len(contrast_rows),
        "species_summary_rows_checked": nrows,
        "random_stratum_permutations_replayed": rng_draws,
        "farthest_steps_coordinate_replayed": fps_steps,
        "farthest_replay_coverage": "all strata, first & last seed full path in full archive; first seed up to first three positions in each deletion",
        "zero_reference_rows": len(zrows),
        "implementation_checks": "passed",
    }
    save_json(ANALYSIS_DIR / "validation/replay_checks.json", info)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
