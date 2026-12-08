"""Select and publish every draw before the scoring stage can open any labels."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from common import DESIGN, ANALYSIS_DIR, atomic, read_csv, save_json, sha, write_csv

CFG = json.loads(DESIGN.read_text())
FEATURES = ANALYSIS_DIR / "features"
OUT = ANALYSIS_DIR / "selection"
METHODS = ("random", "farthest")


def assign_quotas(groups, total, budget):
    quotas = {key: len(ids) * budget // total for key, ids in groups.items()}
    ranked = sorted(groups, key=lambda key: (-(len(groups[key]) * budget % total), key))
    for key in ranked[: budget - sum(quotas.values())]:
        quotas[key] += 1
    return quotas


def strata(groups, total, budget):
    groups = dict(groups)
    changes = []
    while True:
        q = assign_quotas(groups, total, budget)
        zeros = sorted(k for k, n in q.items() if not n)
        if not zeros:
            return groups, q, changes
        key = zeros[0]
        neighbors = [k for k in groups if k[0] == key[0] and k != key]
        if not neighbors:
            raise ValueError(f"{key[0]} cannot receive a positive quota")

        def distance(k):
            return min(abs(a - b) for a in key[1] for b in k[1]), k[1][0]

        other = min(neighbors, key=distance)
        joined = key[0], tuple(sorted(key[1] + other[1]))
        groups[joined] = np.sort(np.concatenate([groups.pop(key), groups.pop(other)]))
        changes.append([key, other, joined])


def stratum_seed(seed, site, bins):
    key = f"{seed}|{site}|{','.join(map(str, bins))}"
    return int.from_bytes(hashlib.sha256(key.encode("ascii")).digest()[:16], "little")


def draws(ids, vectors, site, bins, quota, seeds):
    distances = cdist(vectors, vectors, metric="sqeuclidean")
    random = np.empty((len(seeds), quota), dtype=np.int32)
    farthest = np.empty_like(random)
    for i, seed in enumerate(seeds):
        rng = np.random.Generator(np.random.PCG64(stratum_seed(seed, site, bins)))
        order = rng.permutation(len(ids))[:quota]
        random[i] = ids[order]
        pos = order[0]
        nearest = np.full(len(ids), np.inf)
        for j in range(quota):
            farthest[i, j] = ids[pos]
            if j + 1 < quota:
                np.minimum(nearest, distances[pos], out=nearest)
                nearest[pos] = -np.inf
                pos = int(nearest.argmax())
    return random, farthest


def calculate(job):
    key, site, bins, ids, max_q, cache = job
    dest = cache / (key + ".npz")
    if dest.exists():
        with np.load(dest, allow_pickle=False) as z:
            if all(z[m].shape == (len(CFG["seeds"]), max_q) for m in METHODS):
                return key
    matrix = np.load(FEATURES / "features.npy", mmap_mode="r", allow_pickle=False)
    vectors = np.ascontiguousarray(matrix[ids], dtype=np.float64)
    rand, far = draws(ids, vectors, site, bins, max_q, CFG["seeds"])
    with atomic(dest, binary=True) as f:
        np.savez(f, random=rand, farthest=far)
    return key


def main():
    rows = read_csv(FEATURES / "window_index.csv")
    if [int(r["index"]) for r in rows] != list(range(len(rows))):
        raise ValueError("Invalid window index")
    windows = [r["window_id"] for r in rows]
    if windows != sorted(set(windows)):
        raise ValueError("Window IDs must be unique and ordered")
    sites = sorted({r["site"] for r in rows})
    dates = sorted({(r["site"], r["local_date"]) for r in rows})
    templates = defaultdict(list)
    blocks = defaultdict(list)
    for i, r in enumerate(rows):
        templates[r["site"], (int(r["time_bin"]),)].append(i)
        blocks[r["site"], r["local_date"]].append(i)
    templates = {k: np.array(ids, dtype=np.int32) for k, ids in templates.items()}
    scenarios = [("full", "", "")] + [
        (f"drop_{site}_{date}", site, date) for site, date in dates
    ]
    planned = {}
    tasks = {}
    allocations, metadata = [], []
    for name, site, day in scenarios:
        keep = np.ones(len(rows), dtype=bool)
        if site:
            keep[blocks[site, day]] = False
        groups = {k: ids[keep[ids]] for k, ids in templates.items() if keep[ids].any()}
        n = int(keep.sum())
        k = n // 10
        missing = sorted(set(sites) - {s for s, bins in groups})
        if not k:
            metadata.append(
                [
                    name,
                    site,
                    day,
                    n,
                    k,
                    10 * k,
                    0,
                    "zero_budget",
                    ",".join(missing),
                    "[]",
                ]
            )
            continue
        try:
            groups, q, changes = strata(groups, n, k)
        except ValueError as err:
            metadata.append(
                [name, site, day, n, k, 10 * k, 0, str(err), ",".join(missing), "[]"]
            )
            continue
        plan = []
        for (s, bins), ids in sorted(groups.items()):
            bins_text = ",".join(map(str, bins))
            key = hashlib.sha256(
                f"{s}|{bins_text}|".encode() + ids.tobytes()
            ).hexdigest()
            quota = q[s, bins]
            plan.append((key, quota))
            allocations.append([name, s, bins_text, len(ids), quota])
            if key not in tasks or tasks[key][3] < quota:
                tasks[key] = s, bins, ids, quota
        planned[name] = plan
        metadata.append(
            [
                name,
                site,
                day,
                n,
                k,
                10 * k,
                k / n,
                "ok",
                ",".join(missing),
                json.dumps(changes),
            ]
        )
    write_csv(
        OUT / "scenarios.csv",
        [
            "scenario",
            "drop_site",
            "drop_date",
            "N",
            "K",
            "listening_seconds",
            "budget_fraction",
            "status",
            "missing_sites",
            "merges",
        ],
        metadata,
    )
    write_csv(
        OUT / "quotas.csv", ["scenario", "site", "bins", "N_h", "n_h"], allocations
    )
    keyspace = hashlib.sha256(
        (sha(DESIGN) + sha(FEATURES / "SHA256SUMS") + sha(Path(__file__))).encode()
    ).hexdigest()
    cache = ANALYSIS_DIR / ".cache/draws" / keyspace
    cache.mkdir(parents=True, exist_ok=True)
    jobs = [(key, *args, cache) for key, args in tasks.items()]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for i, _ in enumerate(pool.map(calculate, jobs), 1):
            if i % 20 == 0:
                print(
                    f"Generated {i}/{len(jobs)} distinct stratum candidate sets",
                    flush=True,
                )
    for name, plan in planned.items():
        columns = {m: [] for m in METHODS}
        for key, quota in plan:
            with np.load(cache / (key + ".npz"), allow_pickle=False) as z:
                for m in METHODS:
                    columns[m].append(z[m][:, :quota])
        both = {m: np.concatenate(columns[m], axis=1) for m in METHODS}
        for v in both.values():
            if np.any(np.diff(np.sort(v, axis=1), axis=1) == 0):
                raise ValueError(f"Duplicate window in {name}")
        with atomic(OUT / "draws" / (name + ".npz"), binary=True) as f:
            np.savez_compressed(f, **both)
        if name == "full":
            with atomic(OUT / "full_window_ids.csv.gz", binary=True) as raw:
                with gzip.GzipFile(
                    filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=5
                ) as gz:
                    gz.write(b"method,seed,window_id\n")
                    for m, array in both.items():
                        for seed, draw in zip(CFG["seeds"], array):
                            gz.write(
                                "".join(
                                    f"{m},{seed},{windows[idx]}\n" for idx in draw
                                ).encode()
                            )
    save_json(
        OUT / "metadata.json",
        {
            "window_index_sha256": sha(FEATURES / "window_index.csv"),
            "features_sha256": sha(FEATURES / "features.npy"),
            "features_manifest": sha(FEATURES / "SHA256SUMS"),
            "seeds": CFG["seeds"],
            "methods": METHODS,
            "scenarios_planned": len(scenarios),
            "scenarios_drawn": len(planned),
            "distinct_stratum_sets": len(tasks),
            "encoding": "NPZ arrays [seed ordinal, draw order] are int32 indices into features/window_index.csv; strata concatenate in site/bin order. Only equivalent candidate sets reuse deterministic prefixes.",
        },
    )
    print(
        f"{len(planned)}/{len(scenarios)} populations, {len(CFG['seeds'])} paired seeds",
        flush=True,
    )


if __name__ == "__main__":
    main()
