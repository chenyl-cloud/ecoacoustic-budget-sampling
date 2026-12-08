"""Construct the scoring references against the exact, label-free 10 s window manifest."""

import argparse
import csv
import hashlib
import json
import os
import tempfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, ROUND_CEILING
from pathlib import Path


TEN = Decimal(10)
ZERO = Decimal(0)
CODE = "Species eBird Code"
START = "Start Time (s)"
END = "End Time (s)"


def digest(path):
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(block)
    return hasher.hexdigest()


def rows(path, fields):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not set(fields) <= set(reader.fieldnames or ()):
            raise ValueError(
                f"{path}: expected fields {fields}, got {reader.fieldnames}"
            )
        for row in reader:
            if None in row or any(row[key] is None for key in fields):
                raise ValueError(f"{path}:{reader.line_num}: malformed CSV row")
            yield reader.line_num, row


@contextmanager
def table(directory, filename, columns):
    with (directory / filename).open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        yield writer


def as_decimal(value):
    number = Decimal(value)
    if not number.is_finite():
        raise ValueError(f"non-finite number {value!r}")
    return number


def seconds(value):
    return format(value, "f")


@dataclass
class Recording:
    site: str
    rate: int
    frames: int
    complete: int
    tail_frames: int

    @property
    def duration(self):
        return Decimal(self.frames) / self.rate

    @property
    def boundary(self):
        return TEN * self.complete


def load_catalogue(inputs):
    birds = {}
    for n, row in rows(inputs["species"], [CODE, "Scientific Name", "Common Name"]):
        code = row[CODE]
        if not code or code != code.strip() or code in birds:
            raise ValueError(f"species.csv:{n}: invalid or duplicate code {code!r}")
        birds[code] = (row["Scientific Name"], row["Common Name"])
    if not birds:
        raise ValueError("empty species.csv")
    recordings = {}
    numeric = ["sample_rate", "frames", "full_windows", "tail_frames"]
    for n, row in rows(inputs["recordings"], ["recording_id", "site", *numeric]):
        rid = row["recording_id"]
        rec = Recording(row["site"], *(int(row[key]) for key in numeric))
        if (
            not rid
            or rid in recordings
            or not rec.site
            or rec.rate <= 0
            or rec.frames <= 0
            or divmod(rec.frames, rec.rate * 10) != (rec.complete, rec.tail_frames)
        ):
            raise ValueError(f"recordings.csv:{n}: invalid recording {rid!r}")
        recordings[rid] = rec

    filenames = {}
    for n, row in rows(inputs["audio"], ["filename", "recording_id"]):
        name, rid = row["filename"], row["recording_id"]
        if not name or name in filenames or rid not in recordings:
            raise ValueError(
                f"audio.csv:{n}: invalid or duplicate file {name!r} ({rid!r})"
            )
        filenames[name] = rid
    if len(filenames) != len(recordings) or set(filenames.values()) != set(recordings):
        raise ValueError("audio filenames and blind recording IDs are not one-to-one")

    windows = {}
    slots = {}
    for n, row in rows(
        inputs["windows"], ["window_id", "recording_id", "start_s", "end_s"]
    ):
        wid, rid = row["window_id"], row["recording_id"]
        start, end = as_decimal(row["start_s"]), as_decimal(row["end_s"])
        key = (rid, int(start // TEN))
        if (
            not wid
            or wid in windows
            or key in slots
            or rid not in recordings
            or start < 0
            or start % TEN != 0
            or end != start + TEN
            or end > recordings[rid].boundary
        ):
            raise ValueError(f"windows.csv:{n}: invalid or duplicate window {wid!r}")
        slots[key] = wid
        windows[wid] = rid
    if not windows or sum(rec.complete for rec in recordings.values()) != len(windows):
        raise ValueError("incomplete or empty blind window manifest")
    return birds, recordings, filenames, windows, slots


def annotate(inputs, destination, birds, recordings, filenames, slots):
    labels = defaultdict(set)
    source, retained, crossing, tail_only = (Counter() for _ in range(4))
    record_rows, tail_counts, warning_counts = Counter(), Counter(), Counter()
    tail_seconds = defaultdict(Decimal)
    paired_recordings = set()
    first_source_line = {}
    issues = 0
    raw_rows = 0
    with (
        table(
            destination,
            "tail_events.csv",
            "annotation_line recording_id species source_start_s source_end_s "
            "tail_start_s tail_end_s trimmed_s kind",
        ) as tails,
        table(
            destination,
            "annotation_audit.csv",
            "annotation_line filename recording_id species source_start_s source_end_s issue action",
        ) as audit,
        table(
            destination,
            "event_windows.csv",
            "annotation_line recording_id species source_start_s source_end_s valid_start_s "
            "valid_end_s first_window_id last_window_id n_complete_windows",
        ) as events,
    ):
        for line, row in rows(inputs["annotations"], ["Filename", CODE, START, END]):
            raw_rows += 1
            name, code = row["Filename"], row[CODE]
            rid = filenames.get(name)
            prefix = [line, name, rid, code, row[START], row[END]]
            # Compare every supplied CSV field, including the frequency bounds.
            all_fields = tuple(row.values())
            if all_fields in first_source_line:
                warning_counts["duplicate_extra_rows"] += 1
                audit.writerow(
                    [
                        *prefix,
                        "duplicate_source_row",
                        f"retained; first_source_line={first_source_line[all_fields]}",
                    ]
                )
            else:
                first_source_line[all_fields] = line
            try:
                if rid is None:
                    raise ValueError("filename_unpaired")
                paired_recordings.add(rid)
                if code not in birds:
                    raise ValueError("unknown_species")
                start, end = as_decimal(row[START]), as_decimal(row[END])
                if end < start:
                    raise ValueError("reversed_interval")
            except (InvalidOperation, ValueError) as error:
                audit.writerow(
                    [*prefix, str(error) or "invalid_decimal", "seal_blocked"]
                )
                issues += 1
                continue

            if start == end:
                audit.writerow([*prefix, "zero_duration", "no_positive_duration"])
                warning_counts["zero_duration"] += 1
                continue
            rec = recordings[rid]
            in_start, in_end = max(ZERO, start), min(rec.duration, end)
            if in_end <= in_start:
                audit.writerow(
                    [*prefix, "outside_recording", "no_positive_audio_intersection"]
                )
                warning_counts["outside_recording"] += 1
                continue
            if start != in_start or end != in_end:
                audit.writerow(
                    [*prefix, "partially_outside_recording", "clipped_to_audio"]
                )
                warning_counts["partially_outside_recording"] += 1
            record_rows[rid] += 1
            source[code] += 1
            keep_end = min(in_end, rec.boundary)
            first_wid = last_wid = ""
            n_overlaps = 0
            if keep_end > in_start:
                retained[code] += 1
                first = int(in_start // TEN)
                stop = int((keep_end / TEN).to_integral_value(rounding=ROUND_CEILING))
                first_wid, last_wid = slots[rid, first], slots[rid, stop - 1]
                n_overlaps = stop - first
                for index in range(first, stop):
                    labels[slots[rid, index]].add(code)
            events.writerow(
                [
                    line,
                    rid,
                    code,
                    row[START],
                    row[END],
                    seconds(in_start),
                    seconds(in_end),
                    first_wid,
                    last_wid,
                    n_overlaps,
                ]
            )
            tail_start = max(in_start, rec.boundary)
            if in_end > tail_start:
                trimmed = in_end - tail_start
                kind = "crossing" if in_start < rec.boundary else "tail_only"
                (crossing if kind == "crossing" else tail_only)[code] += 1
                tail_counts[rid, kind] += 1
                tail_seconds[rid] += trimmed
                tails.writerow(
                    [
                        line,
                        rid,
                        code,
                        row[START],
                        row[END],
                        seconds(tail_start),
                        seconds(in_end),
                        seconds(trimmed),
                        kind,
                    ]
                )
        for name, rid in filenames.items():
            if rid not in paired_recordings:
                audit.writerow(
                    [
                        "",
                        name,
                        rid,
                        "",
                        "",
                        "",
                        "filename_absent_from_annotations",
                        "seal_blocked_pending_pair_confirmation",
                    ]
                )
                issues += 1
            elif not record_rows[rid]:
                audit.writerow(
                    [
                        "",
                        name,
                        rid,
                        "",
                        "",
                        "",
                        "paired_without_valid_events",
                        "retain_all_windows_as_zero",
                    ]
                )
                warning_counts["paired_without_valid_events"] += 1
    if issues:
        raise ValueError(
            f"{issues} input issue(s); inspect {destination / 'annotation_audit.csv'}"
        )
    counts = dict(
        source=source, retained=retained, crossing=crossing, tail_only=tail_only
    )
    return (
        labels,
        counts,
        record_rows,
        tail_counts,
        tail_seconds,
        warning_counts,
        raw_rows,
    )


def write_reference(inputs, destination):
    birds, recordings, filenames, windows, slots = load_catalogue(inputs)
    (labels, counts, record_rows, tail_counts, tail_seconds, warnings, raw_rows) = (
        annotate(inputs, destination, birds, recordings, filenames, slots)
    )
    codes = sorted(birds)
    global_counts, site_counts, denominator = Counter(), Counter(), Counter()
    with table(
        destination, "window_labels.csv", "window_id recording_id " + " ".join(codes)
    ) as out:
        for wid, rid in windows.items():
            present = labels.get(wid, set())
            site = recordings[rid].site
            denominator[site] += 1
            global_counts.update(present)
            site_counts.update((site, code) for code in present)
            out.writerow([wid, rid, *(int(code in present) for code in codes)])
    with (
        table(
            destination,
            "reference.csv",
            "species scientific_name common_name source_events retained_events crossing_events "
            "tail_only_events positive_windows total_windows p_s",
        ) as out,
        table(
            destination,
            "site_reference.csv",
            "site species positive_windows total_windows p_s",
        ) as site_out,
    ):
        for code in codes:
            hits = global_counts[code]
            out.writerow(
                [
                    code,
                    *birds[code],
                    *(
                        counts[key][code]
                        for key in ("source", "retained", "crossing", "tail_only")
                    ),
                    hits,
                    len(windows),
                    seconds(Decimal(hits) / len(windows)),
                ]
            )
        for site in sorted({rec.site for rec in recordings.values()}):
            total = denominator[site]
            for code in codes:
                hits = site_counts[site, code]
                site_out.writerow(
                    [
                        site,
                        code,
                        hits,
                        total,
                        seconds(Decimal(hits) / total) if total else "",
                    ]
                )
    with table(
        destination,
        "tail_recordings.csv",
        "recording_id site valid_source_events full_windows tail_frames sample_rate tail_s "
        "crossing_events tail_only_events sum_event_tail_s",
    ) as out:
        for rid, rec in recordings.items():
            out.writerow(
                [
                    rid,
                    rec.site,
                    record_rows[rid],
                    rec.complete,
                    rec.tail_frames,
                    rec.rate,
                    seconds(Decimal(rec.tail_frames) / rec.rate),
                    tail_counts[rid, "crossing"],
                    tail_counts[rid, "tail_only"],
                    seconds(tail_seconds[rid]),
                ]
            )
    from_source = set(counts["source"])
    from_windows = set(global_counts)
    valid_events = sum(counts["source"].values())
    zero_duration = warnings["zero_duration"]
    outside = warnings["outside_recording"]
    if raw_rows != valid_events + zero_duration + outside:
        raise ValueError("Annotation rows do not reconcile")
    return {
        "recordings": len(recordings),
        "sites": len(denominator),
        "windows": len(windows),
        "zero_windows": len(windows) - len(labels),
        "species_in_checklist": len(codes),
        "species_in_source": sorted(from_source),
        "species_in_windows": sorted(from_windows),
        "species_only_in_tail": sorted(from_source - from_windows),
        "species_absent_in_source": sorted(set(codes) - from_source),
        "annotation_rows": raw_rows,
        "valid_source_events": valid_events,
        "row_reconciliation": {
            "source_rows": raw_rows,
            "zero_duration": zero_duration,
            "positive_duration_outside_audio": outside,
            "positive_duration_in_audio": valid_events,
        },
        "duplicate_extra_rows_retained": warnings["duplicate_extra_rows"],
        "events_on_complete_windows": sum(counts["retained"].values()),
        "crossing_events": sum(counts["crossing"].values()),
        "tail_only_events": sum(counts["tail_only"].values()),
        "sum_event_tail_s": seconds(sum(tail_seconds.values(), ZERO)),
        "annotation_warnings": dict(warnings),
        "unit": "binary presence per species per unique complete 10 s recording window",
        "interval_rule": "positive-duration intersection; endpoint contact contributes zero",
        "event_tail_seconds": "sum over boxes; overlapping calls can share wall-clock seconds",
        "taxonomy": "verbatim eBird codes joined exactly to this release's species.csv",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    target = args.out / "reference"
    if target.exists():
        raise SystemExit(f"Reference output directory already exists: {target}")
    inputs = {
        "recordings": args.out / "blind/recordings.csv",
        "windows": args.out / "blind/windows.csv",
        "audio": args.out / "audit/audio.csv",
        "species": args.raw / "species.csv",
        "annotations": args.raw / "annotations.csv",
    }
    initial = {name: digest(path) for name, path in inputs.items()}
    stage = Path(tempfile.mkdtemp(prefix=".reference-", dir=args.out))
    try:
        result = write_reference(inputs, stage)
        if initial != {name: digest(path) for name, path in inputs.items()}:
            raise ValueError("input changed during sealing")
        result["inputs_sha256"] = initial
        result["scoring_script_sha256"] = digest(Path(__file__))
        (stage / "summary.json").write_text(
            json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        hashes = [f"{digest(path)}  {path.name}\n" for path in sorted(stage.iterdir())]
        (stage / "SHA256SUMS").write_text("".join(hashes), encoding="ascii")
        os.rename(stage, target)
    except Exception:
        print(f"Unpublished scoring stage retained for diagnosis: {stage}", flush=True)
        raise
    print(
        f"Counted {result['windows']} complete windows from {result['recordings']} recordings at {target}"
    )


if __name__ == "__main__":
    main()
