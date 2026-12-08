"""Replay the experiment in a fresh output directory and compare it with the release."""

import argparse
import csv
import gzip
import itertools
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from common import ARTIFACTS, ROOT, checksum_file, verify_manifest
from verify_artifacts import verify_sources

TOLERANCE = 5e-12


def run(module, env, *args):
    cmd = [
        sys.executable,
        "-B",
        str(ROOT / "scripts" / (module + ".py")),
        *map(str, args),
    ]
    subprocess.run(cmd, env=env, cwd=ROOT, check=True)


def manifest(path):
    checksum_file(path / "SHA256SUMS", [p for p in path.rglob("*") if p.is_file()])


def csv_rows(path):
    read = gzip.open if path.suffix == ".gz" else open
    with read(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.reader(f)


def same_cells(x, y):
    for left, right in zip(x, y, strict=True):
        if left == right:
            continue
        try:
            a, b = float(left), float(right)
        except ValueError:
            return False
        if not math.isclose(a, b, abs_tol=TOLERANCE, rel_tol=0):
            return False
    return True


def compare(path, ref):
    if path.read_bytes() == ref.read_bytes():
        return
    if path.suffix in (".csv", ".gz"):
        for i, (left, right) in enumerate(
            itertools.zip_longest(csv_rows(path), csv_rows(ref)), 1
        ):
            if (
                left is None
                or right is None
                or len(left) != len(right)
                or not same_cells(left, right)
            ):
                raise ValueError(f"{path.name}, CSV row {i}: {left!r} vs {right!r}")
        return
    if path.suffix == ".npz":
        with (
            np.load(path, allow_pickle=False) as a,
            np.load(ref, allow_pickle=False) as b,
        ):
            if set(a.files) != set(b.files):
                raise ValueError(f"Array names changed in {path.name}")
            for key in a.files:
                left, right = a[key], b[key]
                if left.shape != right.shape or left.dtype != right.dtype:
                    raise ValueError(f"{path.name}/{key}: shape or dtype changed")
                if left.dtype.kind in "fc":
                    np.testing.assert_allclose(
                        left,
                        right,
                        atol=TOLERANCE,
                        rtol=0,
                        err_msg=f"{path.name}/{key}",
                    )
                else:
                    np.testing.assert_array_equal(
                        left, right, err_msg=f"{path.name}/{key}"
                    )
        return
    if path.name == "features.npy":
        a, b = (np.load(p, allow_pickle=False) for p in (path, ref))
        if a.shape != b.shape or a.dtype != b.dtype:
            raise ValueError("Feature shape or dtype changed")
        np.testing.assert_allclose(a, b, atol=5e-6, rtol=0, err_msg=path.name)
        return
    if path.name == "summary.json":
        actual = json.loads(path.read_bytes())
        actual.pop("scoring_script_sha256")
        if actual == json.loads(ref.read_bytes()):
            return
    raise ValueError(f"Reproduced file differs: {path.name}")


def compare_tables(out, relative):
    release = ARTIFACTS / relative
    files = sorted(
        p.relative_to(release)
        for p in release.rglob("*")
        if p.is_file()
        and (
            p.suffix in (".csv", ".gz", ".npy", ".npz")
            or p.name in {"audio_summary.json", "summary.json"}
        )
        and p.name not in ("initial_decode_errors.csv",)
    )
    for item in files:
        compare(out / item, release / item)
    return len(files)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="New directory for generated artifacts.",
    )
    parser.add_argument(
        "--from-audio",
        type=Path,
        metavar="DATA_DIR",
        help="Rebuild the population, expert reference and features from the official source files.",
    )
    args = parser.parse_args()
    output = args.output.resolve()
    source = args.from_audio.resolve() if args.from_audio else None
    archived = {
        ROOT / "scripts",
        ROOT / "data",
        ROOT / "config",
        ARTIFACTS,
        ROOT / "figures",
        ROOT / "docs",
        ROOT / ".git",
    }
    if (
        output == ROOT
        or ROOT.is_relative_to(output)
        or any(output.is_relative_to(p) for p in archived)
    ):
        parser.error(
            "Use a fresh directory outside the tracked source, configuration and artifacts"
        )
    if output.exists():
        parser.error("The output directory must be new")
    verify_manifest(ROOT / "SHA256SUMS")
    output.mkdir(parents=True)
    pop = output / "population" if source else ARTIFACTS / "population"
    env = dict(
        os.environ,
        ECO_ANALYSIS_DIR=str(output),
        ECO_POPULATION_DIR=str(pop),
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        BLIS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONHASHSEED="0",
    )
    if source:
        env["ECO_DATA_DIR"] = str(source)
        verify_sources(source, {"soundscape_data.zip", "recording_location.csv"})
        run("build_population", env, "--raw", source, "--out", pop)
        run("compute_features", env)
    else:
        shutil.copytree(ARTIFACTS / "features", output / "features")
    manifest(output / "features")
    run("sample_windows", env)
    manifest(output / "selection")
    if source:
        verify_sources(source, {"annotations.csv", "species.csv", "description.pdf"})
        run("build_reference", env, "--raw", source, "--out", pop)
        run("check_reference", env, "--raw", source, "--out", pop)
    run("score_windows", env)
    manifest(output / "scores")
    run("audit_results", env)
    checked = sum(
        compare_tables(output / stage, stage)
        for stage in ("features", "selection", "scores")
    )
    if source:
        checked += compare_tables(pop, "population")
    print(
        f"Reproduced {checked} scientific tables and arrays from {'original audio' if source else 'included features'}."
    )


if __name__ == "__main__":
    main()
