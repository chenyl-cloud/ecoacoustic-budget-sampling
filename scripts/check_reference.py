"""Implementation self-check: reconstruct occupancy directly from source intervals."""

import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal
import json
from pathlib import Path


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify(raw, out):
    recordings = read_csv(out / "blind/recordings.csv")
    windows = read_csv(out / "blind/windows.csv")
    matrix = read_csv(out / "reference/window_labels.csv")
    by_file = {
        r["filename"]: r["recording_id"] for r in read_csv(out / "audit/audio.csv")
    }
    species = {r["Species eBird Code"] for r in read_csv(raw / "species.csv")}
    check(len(by_file) == len(recordings) == 635, "Archive file count")
    check(len(species) == 27, "Source taxonomy")
    check(
        set(windows[0]) == {"window_id", "recording_id", "start_s", "end_s"},
        "Blind window columns",
    )
    check(
        set(recordings[0])
        == {
            "recording_id",
            "site",
            "local_date",
            "local_time",
            "sample_rate",
            "frames",
            "full_windows",
            "tail_frames",
        },
        "Blind recording columns",
    )

    sources = defaultdict(list)
    source_rows = read_csv(raw / "annotations.csv")
    zero_lines = set()
    clipped_or_outside = 0
    recs = {r["recording_id"]: r for r in recordings}
    for line, row in enumerate(source_rows, 2):
        rid = by_file[row["Filename"]]
        code = row["Species eBird Code"]
        left, right = Decimal(row["Start Time (s)"]), Decimal(row["End Time (s)"])
        check(code in species and left <= right, f"Source row {line}")
        if left == right:
            zero_lines.add(line)
            continue
        rec = recs[rid]
        duration = Decimal(rec["frames"]) / Decimal(rec["sample_rate"])
        clipped_or_outside += int(left < 0 or right > duration)
        sources[rid].append((left, right, code))
    audit_lines = {
        int(row["annotation_line"])
        for row in read_csv(out / "reference/annotation_audit.csv")
        if row["annotation_line"]
    }
    check(zero_lines <= audit_lines, "Source-line evidence for zero-duration events")
    check(
        len(windows) == len(matrix) == len({w["window_id"] for w in windows}),
        "Window IDs and rows",
    )
    check(
        set(matrix[0]) == {"window_id", "recording_id"} | species, "Taxonomy in matrix"
    )
    totals, site_totals, denominators = Counter(), Counter(), Counter()
    negative = 0
    for w, m in zip(windows, matrix):
        rid = w["recording_id"]
        check(
            (w["window_id"], rid) == (m["window_id"], m["recording_id"]),
            "Matrix row alignment",
        )
        left, right = int(w["start_s"]), int(w["end_s"])
        # Count from the opposite direction to the sealer: for each retained
        # window take its strict interval intersection with original boxes.
        expected = {
            code for start, end, code in sources[rid] if start < right and end > left
        }
        observed = {code for code in species if m[code] == "1"}
        check(all(m[code] in {"0", "1"} for code in species), "Nonbinary label")
        check(expected == observed, f"Expert evidence mismatch for {w['window_id']}")
        totals.update(expected)
        site = recs[rid]["site"]
        site_totals.update((site, code) for code in expected)
        denominators[site] += 1
        negative += int(not expected)
    reference = read_csv(out / "reference/reference.csv")
    sites = read_csv(out / "reference/site_reference.csv")
    check(
        {r["species"] for r in reference} == species and len(reference) == len(species),
        "Reference list",
    )
    check(
        {(r["site"], r["species"]) for r in sites}
        == {(s, c) for s in denominators for c in species}
        and len(sites) == len(denominators) * len(species),
        "Site reference list",
    )
    for row in reference + sites:
        site, code = row.get("site"), row["species"]
        hit = totals[code] if site is None else site_totals[site, code]
        n = len(windows) if site is None else denominators[site]
        check(
            (int(row["positive_windows"]), int(row["total_windows"])) == (hit, n),
            "Reference counts",
        )
        check(Decimal(row["p_s"]) == Decimal(hit) / n, "Reference proportion")
    summary = json.loads((out / "reference/summary.json").read_text())
    check(
        negative == summary["zero_windows"]
        and len(source_rows) == summary["annotation_rows"],
        "Summary denominators",
    )
    return {
        "source_rows": len(source_rows),
        "zero_length_rows": len(zero_lines),
        "positive_rows_beyond_audio_bounds": clipped_or_outside,
        "recordings": len(recordings),
        "windows": len(windows),
        "zero_windows": negative,
        "binary_labels_checked": len(matrix) * len(species),
        "reference_proportions_checked": len(reference) + len(sites),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.raw, args.out), sort_keys=True))
