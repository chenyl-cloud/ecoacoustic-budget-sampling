"""Shared paths, atomic files, and integrity checks for reproducible archive analysis."""

import csv
import hashlib
import json
import os
from contextlib import contextmanager
from pathlib import Path
from tempfile import NamedTemporaryFile

ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS = ROOT / "artifacts"
ANALYSIS_DIR = Path(os.environ.get("ECO_ANALYSIS_DIR", ROOT / "build/replay")).resolve()
POPULATION_DIR = Path(
    os.environ.get("ECO_POPULATION_DIR", ARTIFACTS / "population")
).resolve()
DATA_DIR = Path(os.environ.get("ECO_DATA_DIR", ROOT / "data/raw")).resolve()
RAW_AUDIO = DATA_DIR / "soundscape_data.zip"
DESIGN = ROOT / "config/analysis.json"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


@contextmanager
def atomic(path, binary=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    mode = (
        {"mode": "wb"} if binary else {"mode": "w", "encoding": "utf-8", "newline": ""}
    )
    with NamedTemporaryFile(
        dir=path.parent, prefix="." + path.name + ".", delete=False, **mode
    ) as tmp:
        name = Path(tmp.name)
        try:
            yield tmp
            tmp.flush()
            os.fsync(tmp.fileno())
            tmp.close()
            name.replace(path)
        finally:
            name.unlink(missing_ok=True)


def save_json(path, value):
    with atomic(path) as f:
        json.dump(value, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")


def write_csv(path, fields, rows):
    with atomic(path) as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields)
        w.writerows(rows)


def checksum_file(path, files):
    files = sorted(set(files))
    with atomic(path) as f:
        for item in files:
            f.write(f"{sha(item)}  {item.relative_to(path.parent)}\n")


def verify_manifest(path):
    seen = set()
    for line in path.read_text().splitlines():
        digest, name = line.split("  ", 1)
        child = path.parent / name
        if (
            child.is_symlink()
            or not child.resolve().is_relative_to(path.parent.resolve())
            or name in seen
            or sha(child) != digest
        ):
            raise ValueError(f"Manifest mismatch: {child}")
        seen.add(name)
    if not seen:
        raise ValueError(f"Empty manifest: {path}")
    return seen
