"""Verify release artifacts and optional original data files using SHA-256."""

import argparse
import hashlib
import json
from pathlib import Path

from common import ROOT, verify_manifest


def source_manifest():
    return json.loads((ROOT / "data/source.json").read_text(encoding="utf-8"))


def verify_sources(directory, names=None):
    """Check version-pinned source bytes using both recorded digests in one pass."""
    selected = [
        r for r in source_manifest()["files"] if names is None or r["filename"] in names
    ]
    if names is not None and set(names) != {r["filename"] for r in selected}:
        raise ValueError("Unknown source filename")
    for item in selected:
        path = directory / item["filename"]
        if path.stat().st_size != item["size"]:
            raise ValueError(f"Unexpected byte count for {path.name}")
        md5, sha = hashlib.md5(), hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
                md5.update(block)
                sha.update(block)
        if (md5.hexdigest(), sha.hexdigest()) != (item["md5"], item["sha256"]):
            raise ValueError(f"Checksum mismatch for {path.name}")
    return len(selected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        help="Also verify a directory containing the five original source files.",
    )
    args = parser.parse_args()
    files = verify_manifest(ROOT / "SHA256SUMS")
    print(f"Verified {len(files)} release files")
    if args.data_dir:
        print(f"Verified {verify_sources(args.data_dir)} original source files")


if __name__ == "__main__":
    main()
