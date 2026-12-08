"""Audit Zenodo 7078499 audio and export the label-blind window population.

Run with the reference FLAC decoder on PATH or set ECO_FLAC. The scoring program joins
its independent annotation inventory to audit/audio.csv. This program uses the
audio ZIP and the release's Site column; it never reads annotation tables.
"""

import argparse
import collections
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile


ZIP_NAME = "soundscape_data.zip"
RELEASE_MD5 = "79cec7baf06770acf0ac0d519de070ca"
NAME = re.compile(r"UHH_(\d+)_(S\d{2})_(\d{8})_(\d{6})\.flac", re.ASCII)
CHUNK = 1024 * 1024
RECORD_FIELDS = [
    "recording_id",
    "site",
    "local_date",
    "local_time",
    "sample_rate",
    "frames",
    "full_windows",
    "tail_frames",
]
AUDIT_FIELDS = [
    "filename",
    "member",
    "recording_id",
    "zip_member_bytes",
    "zip_crc32",
    "encoded_sha256",
    "sample_rate",
    "channels",
    "bit_depth",
    "header_frames",
    "frames",
    "streaminfo_md5",
    "decoded_pcm_md5",
    "decoded_pcm_sha256",
    "integrity_status",
    "decoder_diagnostic",
    "crosscheck_frames",
    "crosscheck_pcm_md5",
    "crosscheck_pcm_sha256",
]


def write_table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as output:
        table = csv.DictWriter(output, fieldnames=fields, lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def name_metadata(filename):
    match = NAME.fullmatch(filename)
    if not match:
        raise ValueError(f"unexpected source filename {filename!r}")
    seq, site, date, time = match.groups()
    moment = datetime.datetime.strptime(date + time, "%Y%m%d%H%M%S")
    return {
        "recording_id": f"r{int(seq):04d}",
        "site": site,
        "local_date": moment.date().isoformat(),
        "local_time": moment.time().isoformat(),
    }


def streaminfo(header):
    # RFC 9639 section 8.2: STREAMINFO is the first metadata block.
    if (
        len(header) != 42
        or header[:4] != b"fLaC"
        or header[4] & 0x7F
        or header[5:8] != b"\x00\x00\x22"
    ):
        raise ValueError("missing FLAC STREAMINFO")
    packed = int.from_bytes(header[18:26], "big")
    return {
        "sample_rate": packed >> 44,
        "channels": 1 + ((packed >> 41) & 7),
        "bit_depth": 1 + ((packed >> 36) & 31),
        "header_frames": packed & ((1 << 36) - 1),
        "streaminfo_md5": header[26:42].hex(),
    }


def decode_member(archive, info, decoder):
    # Spool a single encoded member; no complete archive extraction and no PCM
    # files on disk. Reading through EOF also invokes zipfile's CRC validation.
    sha = hashlib.sha256()
    # Pass the raw descriptor to flac after inspecting STREAMINFO. Buffered
    # read-ahead would otherwise leave the subprocess at a later byte offset.
    with tempfile.TemporaryFile(buffering=0) as encoded:
        with archive.open(info) as entry:
            for block in iter(lambda: entry.read(CHUNK), b""):
                sha.update(block)
                encoded.write(block)
        if encoded.tell() != info.file_size:
            raise ValueError("ZIP member length mismatch")
        encoded.seek(0)
        meta = streaminfo(encoded.read(42))
        encoded.seek(0)
        pcm_md5 = hashlib.md5()
        pcm_sha = hashlib.sha256()
        decoded_bytes = 0
        second = {}
        diagnostic = ""
        command = [
            decoder,
            "--decode",
            "--stdout",
            "--silent",
            "--force-raw-format",
            "--endian=little",
            "--sign=signed",
            "-",
        ]
        with (
            tempfile.TemporaryFile() as errors,
            subprocess.Popen(
                command, stdin=encoded, stdout=subprocess.PIPE, stderr=errors
            ) as proc,
        ):
            for block in iter(lambda: proc.stdout.read(CHUNK), b""):
                pcm_md5.update(block)
                pcm_sha.update(block)
                decoded_bytes += len(block)
            status = proc.wait()
            errors.seek(0)
            diagnostic = errors.read().decode(errors="replace").strip()
        if status or diagnostic:
            if (
                status != 1
                or diagnostic != "-: ERROR, MD5 signature mismatch"
                or not meta["header_frames"]
                or meta["streaminfo_md5"] == "0" * 32
                or (meta["sample_rate"], meta["channels"], meta["bit_depth"])
                != (32000, 1, 16)
            ):
                raise ValueError(f"FLAC decode exited {status}: {diagnostic}")
            encoded.seek(0)
            cmd = [
                sys.executable,
                "-I",
                "-B",
                str(Path(__file__).with_name("pcm_check.py")),
            ]
            check = subprocess.run(cmd, stdin=encoded, capture_output=True, text=True)
            if check.returncode or check.stderr.strip():
                raise ValueError(
                    f"Independent FLAC decode exited {check.returncode}: {check.stderr}"
                )
            second = json.loads(check.stdout)
    bytes_per_frame = meta["channels"] * ((meta["bit_depth"] + 7) // 8)
    frames, rem = divmod(decoded_bytes, bytes_per_frame)
    if rem or frames == 0 or meta["sample_rate"] == 0:
        raise ValueError("invalid decoded PCM frame count or sample rate")
    if meta["header_frames"] and frames != meta["header_frames"]:
        raise ValueError(
            f"FLAC frames: header {meta['header_frames']}, decoded {frames}"
        )
    if second:
        if (
            second["frames"] != frames
            or second["pcm_md5"] != pcm_md5.hexdigest()
            or second["pcm_sha256"] != pcm_sha.hexdigest()
            or pcm_md5.hexdigest() == meta["streaminfo_md5"]
        ):
            raise ValueError(
                "Decoded samples, frame count or source signature diagnosis disagrees"
            )
        integrity = "streaminfo_md5_mismatch_two_decoders_agree"
    elif meta["streaminfo_md5"] == "0" * 32:
        integrity = "streaminfo_md5_absent"
    elif pcm_md5.hexdigest() != meta["streaminfo_md5"]:
        raise ValueError("decoded PCM disagrees with STREAMINFO MD5")
    else:
        integrity = "streaminfo_md5_verified"
    return {
        **meta,
        "frames": frames,
        "decoded_pcm_md5": pcm_md5.hexdigest(),
        "decoded_pcm_sha256": pcm_sha.hexdigest(),
        "integrity_status": integrity,
        "decoder_diagnostic": diagnostic,
        "crosscheck_frames": second.get("frames", ""),
        "crosscheck_pcm_md5": second.get("pcm_md5", ""),
        "crosscheck_pcm_sha256": second.get("pcm_sha256", ""),
        "zip_crc32": f"{info.CRC:08x}",
        "zip_member_bytes": info.file_size,
        "encoded_sha256": sha.hexdigest(),
    }


def read_population(archive, decoder):
    records, audits, errors, skipped = [], [], [], []
    seen = set()
    for info in sorted(archive.infolist(), key=lambda item: item.filename):
        path = PurePosixPath(info.filename)
        if info.is_dir():
            continue
        if "__MACOSX" in path.parts or path.suffix.lower() != ".flac":
            skipped.append({"member": info.filename, "reason": "non-audio ZIP entry"})
            continue
        try:
            rec = name_metadata(path.name)
            rid = rec["recording_id"]
            if rid in seen:
                raise ValueError(f"duplicate source recording ID {rid}")
            seen.add(rid)
            audio = decode_member(archive, info, decoder)
            n, tail = divmod(audio["frames"], 10 * audio["sample_rate"])
            rec.update(
                sample_rate=audio["sample_rate"],
                frames=audio["frames"],
                full_windows=n,
                tail_frames=tail,
            )
            records.append(rec)
            audits.append(
                {
                    "filename": path.name,
                    "member": info.filename,
                    "recording_id": rid,
                    **audio,
                }
            )
            if len(records) % 50 == 0:
                print(f"Decoded {len(records)} audio members", flush=True)
        except (ValueError, OSError, RuntimeError, zipfile.BadZipFile) as err:
            errors.append({"member": info.filename, "error": str(err)})
    return records, audits, errors, skipped


def make_windows(records):
    for rec in records:
        for index in range(rec["full_windows"]):
            yield {
                "window_id": f"{rec['recording_id']}_w{index:06d}",
                "recording_id": rec["recording_id"],
                "start_s": index * 10,
                "end_s": (index + 1) * 10,
            }


def site_rows(records):
    by_site = collections.defaultdict(list)
    for rec in records:
        by_site[rec["site"]].append(rec)
    for site, batch in sorted(by_site.items()):
        seconds = sum(r["frames"] / r["sample_rate"] for r in batch)
        tails = sum(r["tail_frames"] / r["sample_rate"] for r in batch)
        yield {
            "site": site,
            "recordings": len(batch),
            "recording_days": len({r["local_date"] for r in batch}),
            "audio_minutes": f"{seconds / 60:.9f}",
            "full_windows": sum(r["full_windows"] for r in batch),
            "tail_seconds": f"{tails:.9f}",
            "zero_tail_recordings": sum(r["tail_frames"] == 0 for r in batch),
        }


def check_release_metadata(raw, records):
    errors = []
    with (raw / "recording_location.csv").open(
        encoding="utf-8-sig", newline=""
    ) as handle:
        sites = [row["Site"] for row in csv.DictReader(handle)]
    if len(sites) != 4 or len(set(sites)) != len(sites) or "" in sites:
        errors.append(
            {"member": "recording_location.csv", "error": f"Invalid Site list: {sites}"}
        )
    observed = {row["site"] for row in records}
    if set(sites) != observed:
        errors.append(
            {
                "member": "recording_location.csv",
                "error": f"Declared sites {sorted(sites)} differ from decoded sites {sorted(observed)}",
            }
        )
    for row in records:
        if row["sample_rate"] != 32000:
            errors.append(
                {
                    "member": row["recording_id"],
                    "error": f"Published 32000 Hz audio expected, decoded {row['sample_rate']} Hz",
                }
            )
    return errors


def duplicate_rows(records, audits):
    by_id = {row["recording_id"]: row for row in records}
    groups = collections.defaultdict(list)
    for audio in audits:
        rid = audio["recording_id"]
        rec = by_id[rid]
        stamp = f"{rec['site']} {rec['local_date']}T{rec['local_time']}"
        signal = "/".join(
            str(audio[field])
            for field in (
                "sample_rate",
                "channels",
                "bit_depth",
                "frames",
                "decoded_pcm_md5",
            )
        )
        groups["site_local_timestamp", stamp].append(rid)
        groups["identical_pcm", signal].append(rid)
    for (kind, key), ids in sorted(groups.items()):
        if len(ids) > 1:
            for rid in sorted(ids):
                yield {
                    "kind": kind,
                    "key": key,
                    "group_size": len(ids),
                    "recording_id": rid,
                }


def export_population(out, records, audits, skipped):
    records.sort(key=lambda row: row["recording_id"])
    audits.sort(key=lambda row: row["recording_id"])
    write_table(out / "blind/recordings.csv", RECORD_FIELDS, records)
    write_table(
        out / "blind/windows.csv",
        ["window_id", "recording_id", "start_s", "end_s"],
        make_windows(records),
    )
    write_table(out / "audit/audio.csv", AUDIT_FIELDS, audits)
    sites = list(site_rows(records))
    write_table(out / "audit/audio_by_site.csv", list(sites[0]), sites)
    write_table(out / "audit/audio_skipped.csv", ["member", "reason"], skipped)
    duplicates = list(duplicate_rows(records, audits))
    write_table(
        out / "audit/audio_duplicates.csv",
        ["kind", "key", "group_size", "recording_id"],
        duplicates,
    )
    return {
        kind: {
            "groups": len({row["key"] for row in duplicates if row["kind"] == kind}),
            "recordings": sum(row["kind"] == kind for row in duplicates),
        }
        for kind in ("site_local_timestamp", "identical_pcm")
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    path = args.raw / ZIP_NAME
    decoder = shutil.which(os.environ.get("ECO_FLAC", "flac"))
    if not decoder:
        parser.exit(
            1, "FLAC decoder missing; put the reference flac executable on PATH.\n"
        )
    decoder_version = subprocess.check_output([decoder, "--version"], text=True).strip()
    with path.open("rb") as file:
        archive_md5 = hashlib.md5()
        for block in iter(lambda: file.read(8 * CHUNK), b""):
            archive_md5.update(block)
        if archive_md5.hexdigest() != RELEASE_MD5:
            parser.exit(1, f"Official ZIP MD5 mismatch: {archive_md5.hexdigest()}\n")
        file.seek(0)
        with zipfile.ZipFile(file) as archive:
            records, audits, errors, skipped = read_population(archive, decoder)
    nsites = len({r["site"] for r in records})
    errors.extend(check_release_metadata(args.raw, records))
    if len(records) != 635 or nsites != 4:
        errors.append(
            {
                "member": ZIP_NAME,
                "error": f"Decoded {len(records)} recordings at {nsites} sites; expected 635 at 4.",
            }
        )
    args.out.mkdir(parents=True, exist_ok=True)
    # Stage complete files before publishing; a failed run publishes only its
    # diagnostics, and cannot silently change a previously exported population.
    with tempfile.TemporaryDirectory(dir=args.out, prefix=".audio-") as staging:
        stage = Path(staging)
        write_table(stage / "audit/audio_errors.csv", ["member", "error"], errors)
        if not errors:
            duplicate_qc = export_population(stage, records, audits, skipped)
            n = sum(r["full_windows"] for r in records)
            k = n // 10
            summary = {
                "release": "10.5281/zenodo.7078499",
                "archive": path.name,
                "archive_md5": archive_md5.hexdigest(),
                "decoder": decoder_version,
                "timezone": "HST (UTC-10), from release filenames",
                "recordings": len(records),
                "sites": nsites,
                "sample_rate_hz": 32000,
                "full_windows": n,
                "duplicate_qc": duplicate_qc,
                "budget_windows": k,
                "budget_seconds": 10 * k,
                "budget_fraction": k / n,
                "missing_streaminfo_md5": sum(
                    a["streaminfo_md5"] == "0" * 32 for a in audits
                ),
                "source_md5_mismatches_crosschecked": sum(
                    bool(a["crosscheck_frames"]) for a in audits
                ),
                "unknown_header_frames": sum(a["header_frames"] == 0 for a in audits),
            }
            (stage / "audit/audio_summary.json").write_text(
                json.dumps(summary, indent=2) + "\n", encoding="utf-8"
            )
        products = sorted(p for p in stage.rglob("*") if p.is_file())
        for p in products:
            dest = args.out / p.relative_to(stage)
            if (
                dest.is_file()
                and dest.name != "audio_errors.csv"
                and dest.read_bytes() != p.read_bytes()
            ):
                raise ValueError(f"would replace different existing evidence: {dest}")
        for p in products:
            dest = args.out / p.relative_to(stage)
            dest.parent.mkdir(parents=True, exist_ok=True)
            os.replace(p, dest)
    if errors:
        parser.exit(
            1, f"Audio inventory failed; see {args.out / 'audit/audio_errors.csv'}\n"
        )
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
