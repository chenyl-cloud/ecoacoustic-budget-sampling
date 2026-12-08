"""Score the published blind draws against the expert window reference and each retained population."""

import csv
import gzip
import json
from collections import defaultdict
from contextlib import contextmanager

import numpy as np
from scipy.stats import t

from common import (
    DESIGN,
    POPULATION_DIR,
    ANALYSIS_DIR,
    atomic,
    read_csv,
    save_json,
    sha,
    write_csv,
)

SELECTION = ANALYSIS_DIR / "selection"
OUT = ANALYSIS_DIR / "scores"
METHODS = ("random", "farthest")
T95 = None


@contextmanager
def compressed_table(path, header):
    import io

    with atomic(path, binary=True) as target:
        with gzip.GzipFile(
            filename="", fileobj=target, mode="wb", mtime=0, compresslevel=4
        ) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(header)
                yield writer


def score_draws(scenario, rows, quotas, sites, Y, site_col, bin_col, keep):
    nsites = len(sites)
    scope_masks = [keep] + [keep & (site_col == s) for s in sites]
    denom = np.array([mask.sum() for mask in scope_masks])
    if (denom == 0).any():
        raise ValueError("Absent site must be recorded separately before scope scoring")
    reference_counts = np.stack([Y[m].sum(axis=0, dtype=np.int32) for m in scope_masks])
    kscope = np.zeros(nsites + 1, dtype=int)
    with np.load(SELECTION / "draws" / (scenario + ".npz"), allow_pickle=False) as z:
        draws = [z[m] for m in METHODS]
    seeds, k = draws[0].shape
    if k != keep.sum() // 10 or any(a.shape != (seeds, k) for a in draws):
        raise ValueError("Unequal or incorrect draw budget")
    for a in draws:
        if (
            (a < 0).any()
            or (a >= len(Y)).any()
            or not keep[a].all()
            or np.any(np.diff(np.sort(a, axis=1), axis=1) == 0)
        ):
            raise ValueError("Invalid, deleted or duplicated window")
    shape = (len(denom), len(METHODS), seeds, Y.shape[1])
    weighted = np.zeros(shape)
    hits = np.zeros(shape, dtype=np.int32)
    left = 0
    coverage = np.zeros(len(rows), dtype=bool)
    for line in quotas:
        s = line["site"]
        bins = list(map(int, line["bins"].split(",")))
        h = (site_col == s) & np.isin(bin_col, bins) & keep
        n_h, q = int(line["N_h"]), int(line["n_h"])
        if n_h != h.sum() or not q or (coverage & h).any():
            raise ValueError("Stratum coverage or population size mismatch")
        coverage |= h
        si = sites.index(s) + 1
        kscope[[0, si]] += q
        for mi, a in enumerate(draws):
            part = a[:, left : left + q]
            if not h[part].all():
                raise ValueError("Selected ID outside assigned stratum")
            count = Y[part].sum(axis=1, dtype=np.int32)
            weighted[0, mi] += count * (n_h / q)
            weighted[si, mi] += count * (n_h / q)
            hits[0, mi] += count
            hits[si, mi] += count
        if not np.array_equal(draws[0][:, left], draws[1][:, left]):
            raise ValueError("Strategies do not share their stratum starts")
        left += q
    if left != k or not np.array_equal(coverage, keep):
        raise ValueError("Strata do not partition retained population")
    return weighted / denom[:, None, None, None], hits, reference_counts, denom, kscope


def distribution(x):
    q025, q975 = np.quantile(x, [0.025, 0.975])
    delta = float(x.mean())
    se = float(x.std(ddof=1) / np.sqrt(len(x)))
    return [delta, q025, q975, delta - T95 * se, delta + T95 * se]


def optional_median(x):
    if x.shape[1]:
        return np.median(x, axis=1)
    return np.full(len(x), np.nan)


def cell(value):
    return "" if np.isnan(value) else float(value)


def main():
    global T95
    design = json.loads(DESIGN.read_text())
    seeds = design["seeds"]
    T95 = float(t.ppf(0.975, len(seeds) - 1))
    rows = read_csv(ANALYSIS_DIR / "features/window_index.csv")
    sites = sorted({r["site"] for r in rows})
    scopes = ["archive", *sites]
    site_col = np.array([r["site"] for r in rows])
    bin_col = np.array([int(r["time_bin"]) for r in rows])
    day_col = np.array([r["local_date"] for r in rows])
    labels = read_csv(POPULATION_DIR / "reference/window_labels.csv")
    ref = read_csv(POPULATION_DIR / "reference/reference.csv")
    codes = sorted(r["species"] for r in ref)
    if len(codes) != 27 or [r["window_id"] for r in rows] != [
        r["window_id"] for r in labels
    ]:
        raise ValueError("Label matrix and index are misaligned")
    Y = np.array([[int(r[sp]) for sp in codes] for r in labels], dtype=np.uint8)
    totals = Y.sum(axis=0, dtype=np.int32)
    if np.any(Y > 1) or any(
        int(r["positive_windows"]) != totals[codes.index(r["species"])]
        or int(r["total_windows"]) != len(Y)
        for r in ref
    ):
        raise ValueError("Archive reference does not match the window labels")
    cutoff = float(np.quantile(totals[totals > 0], 0.25, method="linear"))
    groups = np.where(
        totals == 0, "absent", np.where(totals <= cutoff, "rare", "common")
    )
    write_csv(
        OUT / "frozen_species_groups.csv",
        ["species", "group", "full_positive_windows", "full_N"],
        zip(codes, groups, totals, [len(Y)] * len(codes)),
    )
    allocations = defaultdict(list)
    for row in read_csv(SELECTION / "quotas.csv"):
        allocations[row["scenario"]].append(row)
    scenarios = read_csv(SELECTION / "scenarios.csv")
    contrast_header = [
        "scenario",
        "drop_site",
        "drop_date",
        "scope",
        "N",
        "K",
        "random_species",
        "farthest_species",
        "random_MAE",
        "farthest_MAE",
    ]
    for metric in ("species", "MAE"):
        contrast_header += [
            f"{metric}_{s}"
            for s in ("delta", "q025", "q975", "mean_mc_lo", "mean_mc_hi")
        ]
    species_header = [
        "scenario",
        "scope",
        "method",
        "species",
        "group",
        "positive_windows",
        "N",
        "reference",
        "mean_estimate",
        "mean_signed_error",
        "mean_absolute_error",
        "median_signed_error",
        "mean_relative_error",
        "median_relative_error",
        "discovery_rate",
    ]
    metric_head = [
        "scenario",
        "scope",
        "method",
        "seed",
        "discovered",
        "MAE",
        "rare_median_signed",
        "rare_median_relative",
        "common_median_signed",
        "common_median_relative",
    ]
    zero_head = [
        "scenario",
        "scope",
        "method",
        "species",
        "seeds",
        "mean_estimate",
        "max_estimate",
        "mean_absolute_error",
        "max_absolute_error",
    ]
    contrasts = []
    full_details = []
    group_rows = []
    deletions = []
    with (
        compressed_table(OUT / "draw_metrics.csv.gz", metric_head) as metrics,
        compressed_table(OUT / "species_statistics.csv.gz", species_header) as details,
        compressed_table(OUT / "zero_reference.csv.gz", zero_head) as zeros,
    ):
        for item in scenarios:
            if item["status"] != "ok":
                continue
            name = item["scenario"]
            keep = ~((site_col == item["drop_site"]) & (day_col == item["drop_date"]))
            estimated, hits, counts, denom, budgets = score_draws(
                name, rows, allocations[name], sites, Y, site_col, bin_col, keep
            )
            if estimated.shape[2] != len(seeds):
                raise ValueError("Missing seed")
            with atomic(OUT / "draw_estimates" / (name + ".npz"), binary=True) as f:
                np.savez_compressed(
                    f,
                    estimated=estimated,
                    detected=(hits > 0),
                    reference_counts=counts,
                    N=denom,
                    K=budgets,
                )
            for si, scope in enumerate(scopes):
                truth = counts[si] / denom[si]
                err = estimated[si] - truth
                mae = np.abs(err).mean(axis=-1)
                discovered = (hits[si] > 0).sum(axis=-1)
                diff_s = discovered[1] - discovered[0]
                diff_e = mae[1] - mae[0]
                if si == 0 and name != "full":
                    deletions.append((diff_s, diff_e))
                contrasts.append(
                    [
                        name,
                        item["drop_site"],
                        item["drop_date"],
                        scope,
                        denom[si],
                        budgets[si],
                        *discovered.mean(axis=1),
                        *mae.mean(axis=1),
                        *distribution(diff_s),
                        *distribution(diff_e),
                    ]
                )
                for mi, method in enumerate(METHODS):
                    median_metrics = []
                    for group in ("rare", "common"):
                        g = groups == group
                        pos = g & (truth > 0)
                        signed = optional_median(err[mi][:, g])
                        relative = optional_median(err[mi][:, pos] / truth[pos])
                        median_metrics.extend([signed, relative])
                        group_rows.append(
                            [
                                name,
                                scope,
                                method,
                                group,
                                int(g.sum()),
                                int(pos.sum()),
                                cell(np.median(signed)),
                                cell(np.median(relative)),
                            ]
                        )
                    for j, seed in enumerate(seeds):
                        metrics.writerow(
                            [
                                name,
                                scope,
                                method,
                                seed,
                                discovered[mi, j],
                                mae[mi, j],
                                *[cell(a[j]) for a in median_metrics],
                            ]
                        )
                    for col, sp in enumerate(codes):
                        estimate = estimated[si, mi, :, col]
                        e = err[mi, :, col]
                        rel = (
                            [e.mean() / truth[col], np.median(e) / truth[col]]
                            if truth[col] > 0
                            else ["", ""]
                        )
                        rec = [
                            name,
                            scope,
                            method,
                            sp,
                            groups[col],
                            counts[si, col],
                            denom[si],
                            truth[col],
                            estimate.mean(),
                            e.mean(),
                            np.abs(e).mean(),
                            np.median(e),
                            *rel,
                            (hits[si, mi, :, col] > 0).mean(),
                        ]
                        details.writerow(rec)
                        if name == "full":
                            full_details.append(rec)
                        if truth[col] == 0:
                            zeros.writerow(
                                [
                                    name,
                                    scope,
                                    method,
                                    sp,
                                    len(seeds),
                                    estimate.mean(),
                                    estimate.max(),
                                    np.abs(e).mean(),
                                    np.abs(e).max(),
                                ]
                            )
    write_csv(OUT / "paired_contrasts.csv", contrast_header, contrasts)
    write_csv(OUT / "full_species.csv", species_header, full_details)
    write_csv(
        OUT / "group_summary.csv",
        [
            "scenario",
            "scope",
            "method",
            "frozen_group",
            "species",
            "positive_reference_species",
            "median_over_seeds_of_group_median_signed",
            "median_over_seeds_of_group_median_relative",
        ],
        group_rows,
    )
    if deletions:
        ds, de = (
            np.asarray([a for a, b in deletions]),
            np.asarray([b for a, b in deletions]),
        )
        write_csv(
            OUT / "sensitivity_by_seed.csv",
            [
                "seed",
                "min_species_delta",
                "max_species_delta",
                "min_MAE_delta",
                "max_MAE_delta",
            ],
            zip(seeds, ds.min(axis=0), ds.max(axis=0), de.min(axis=0), de.max(axis=0)),
        )
    save_json(
        OUT / "metadata.json",
        {
            "axis_order": ["scope", "method", "seed", "species"],
            "scopes": scopes,
            "methods": METHODS,
            "seeds": seeds,
            "species": codes,
            "rare_cutoff_count": cutoff,
            "rare_cutoff_proportion": cutoff / len(Y),
            "paired_mean_t_critical": T95,
            "selection_manifest_sha256": sha(SELECTION / "SHA256SUMS"),
            "scored_populations": sum(r["status"] == "ok" for r in scenarios),
            "proportions": "unit interval, multiply by 100 for percentage points; relative error is dimensionless",
            "relative_zero_policy": "empty relative field for p_s=0; listed in zero_reference.csv.gz",
        },
    )
    print(
        f"Scored {len(contrasts)} population/scope combinations with {len(seeds)} paired draws"
    )


if __name__ == "__main__":
    main()
