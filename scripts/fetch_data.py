#!/usr/bin/env python3
"""Fetch and verify the pinned Zenodo v1 source with resumable byte ranges."""

import argparse
import concurrent.futures
import datetime
import fcntl
import hashlib
from email.utils import parsedate_to_datetime
from http.client import HTTPException, IncompleteRead
import json
import os
from pathlib import Path
import sys
import time
import threading
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from common import DATA_DIR
from verify_artifacts import source_manifest

CACHE = DATA_DIR
RECORD = "https://zenodo.org/api/records/7078499"
BLOCK = 16 * 1024 * 1024
WORKERS = 6
REQUEST_BYTES = 4 * 1024 * 1024
FILES = {
    r["filename"]: (r["size"], r["md5"], r["sha256"])
    for r in source_manifest()["files"]
}


def timestamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def log(message):
    line = f"{timestamp()} {message}"
    with (CACHE / "acquisition.log").open("a", encoding="utf-8") as handle:
        print(line, file=handle, flush=True)
    print(line, flush=True)


def remote(url, headers=None):
    h = {"Accept-Encoding": "identity", "User-Agent": "ecoacoustic-budget-sampling/1.0"}
    h.update(headers or {})
    return urlopen(Request(url, headers=h), timeout=90)


def retry_after(error):
    if not isinstance(error, HTTPError):
        return 0
    raw = error.headers.get("Retry-After", "").strip()
    if raw.isdigit():
        return int(raw)
    try:
        return max(0, parsedate_to_datetime(raw).timestamp() - time.time())
    except (TypeError, ValueError, OverflowError):
        return 0


def retry(operation, label):
    for attempt in range(7):
        try:
            return operation()
        except (OSError, ValueError, HTTPException) as error:
            log(f"retry={attempt + 1} source={label} error={error!r}")
            if attempt == 6:
                raise
            delay = min(2**attempt * 2, 50)
            time.sleep(max(delay, retry_after(error)))


def digest(path):
    md5 = hashlib.md5()
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            md5.update(data)
            sha.update(data)
    return md5.hexdigest(), sha.hexdigest()


def atomic(path, data):
    stage = path.with_name(path.name + ".tmp")
    with stage.open("wb") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())
    stage.replace(path)
    directory = os.open(path.parent, os.O_DIRECTORY)
    try:
        os.fsync(directory)
    finally:
        os.close(directory)


def record_metadata():
    dest = CACHE / "record.json"
    if dest.exists():
        raw = dest.read_bytes()
    else:

        def fetch():
            with remote(RECORD) as r:
                return r.read()

        raw = retry(fetch, RECORD)
    obj = json.loads(raw)
    if str(obj["id"]) != "7078499" or obj["doi"] != "10.5281/zenodo.7078499":
        raise ValueError("unrecognized record")
    by_name = {f["key"]: f for f in obj["files"]}
    for name, (size, md5, _) in FILES.items():
        if (by_name[name]["size"], by_name[name]["checksum"]) != (size, "md5:" + md5):
            raise ValueError("publisher metadata mismatch: " + name)
    if not dest.exists():
        atomic(dest, raw)
    log(
        f"record={obj['doi']} version={obj['metadata'].get('version')} retrieved_sha256={hashlib.sha256(raw).hexdigest()}"
    )


def read_range(url, first, last, size):
    """Return only bytes from an exact 206 range, including a sound short prefix."""
    expected = f"bytes {first}-{last}/{size}"
    length = last + 1 - first
    headers = {"Range": f"bytes={first}-{last}"}
    with remote(f"{url}?range_key={first}-{last}", headers) as resp:
        if resp.status != 206 or resp.headers.get("Content-Range") != expected:
            raise ValueError(
                f"unexpected range: {resp.status} {resp.headers.get('Content-Range')!r}"
            )
        declared = resp.headers.get("Content-Length")
        if declared is not None and int(declared) != length:
            raise ValueError(f"inconsistent Content-Length {declared} for {expected}")
        if resp.headers.get("Content-Encoding", "identity").lower() != "identity":
            raise ValueError("encoded response cannot supply original byte offsets")
        data = bytearray()
        try:
            while len(data) < length:
                chunk = resp.read1(min(256 * 1024, length - len(data)))
                if not chunk:
                    return data, EOFError(f"short response at byte {first + len(data)}")
                data.extend(chunk)
        except IncompleteRead as err:
            data.extend(err.partial)
            if len(data) < length:
                return data, err
            raise ValueError("invalid final fragment length") from err
        except (OSError, HTTPException) as err:
            return data, err
        if len(data) != length or resp.read(1):
            raise ValueError("overlong ranged response")
        return data, None


class RangeLedger:
    """Atomic shared progress after durable, non-overlapping writes to the ZIP."""

    def __init__(self, path, fd, size, starts, prefixes):
        self.path = path
        self.fd = fd
        self.size = size
        self.done = starts
        self.prefixes = prefixes
        self.lock = threading.Lock()
        self.stop = threading.Event()
        self.pause_until = 0

    def save(self):
        state = {
            "size": self.size,
            "block": BLOCK,
            "starts": sorted(self.done),
            "prefixes": self.prefixes,
        }
        atomic(self.path, json.dumps(state).encode())

    def restore(self, start, length):
        with self.lock:
            entry = self.prefixes.get(str(start))
        h = hashlib.sha256()
        if not entry:
            return 0, h
        count = entry["bytes"]
        if type(count) is not int or not 0 < count < length:
            raise ValueError(f"invalid prefix length at {start}")
        data = os.pread(self.fd, count, start)
        h.update(data)
        if len(data) == count and h.hexdigest() == entry["sha256"]:
            return count, h
        with self.lock:
            log(f"discard invalid prefix: start={start} bytes={count}")
            del self.prefixes[str(start)]
            self.save()
        return 0, hashlib.sha256()

    def commit(self, start, count, length, data, h):
        pending = memoryview(data)
        while pending:
            written = os.pwrite(self.fd, pending, start + count)
            if written <= 0:
                raise OSError("short local write")
            pending = pending[written:]
            count += written
        h.update(data)
        os.fsync(self.fd)
        with self.lock:
            if count == length:
                self.done.add(start)
                self.prefixes.pop(str(start), None)
            else:
                self.prefixes[str(start)] = {"bytes": count, "sha256": h.hexdigest()}
            self.save()
            total = (self.size + BLOCK - 1) // BLOCK
            if count == length and (
                len(self.done) % 10 == 0 or len(self.done) in {1, total}
            ):
                log(f"progress blocks={len(self.done)}/{total}")
        return count

    def cooldown(self, delay):
        with self.lock:
            self.pause_until = max(self.pause_until, time.monotonic() + delay)

    def ready(self):
        while not self.stop.is_set():
            with self.lock:
                delay = self.pause_until - time.monotonic()
            if delay <= 0:
                return True
            self.stop.wait(delay)
        return False


def fetch_block(url, ledger, start):
    length = min(BLOCK, ledger.size - start)
    count, h = ledger.restore(start, length)
    failures = 0
    while count < length and ledger.ready():
        first = start + count
        last = min(start + length, first + REQUEST_BYTES) - 1
        try:
            data, error = read_range(url, first, last, ledger.size)
        except (OSError, ValueError, HTTPException) as exc:
            data, error = b"", exc
        if data:
            count = ledger.commit(start, count, length, data, h)
            failures = 0
        if error is None:
            continue
        if not data:
            failures += 1
        log(
            f"range_issue bytes={first}-{last} saved={count}/{length} "
            f"consecutive_no_progress={failures} error={error!r}"
        )
        delay = retry_after(error)
        if delay:
            ledger.cooldown(delay)
        if failures >= 7:
            raise RuntimeError(
                f"no progress for bytes {start + count}-{last}"
            ) from error
        ledger.stop.wait(min(2**failures, 50) if failures else 0.25)


def large(url, dest, size):
    stage = dest.with_name(dest.name + ".part")
    ledger = dest.with_name(dest.name + ".parts.json")
    expected = list(range(0, size, BLOCK))
    done, prefixes = set(), {}
    if ledger.exists():
        info = json.loads(ledger.read_text())
        if info["size"] != size or info["block"] != BLOCK or not stage.exists():
            raise ValueError("resume ledger incompatible with staged input")
        done = set(info["starts"])
        prefixes = info.get("prefixes", {})
        allowed = {str(start) for start in expected if start not in done}
        if (
            not done.issubset(expected)
            or not set(prefixes).issubset(allowed)
            or stage.stat().st_size != size
        ):
            raise ValueError("resume ledger or staging size invalid")
    with stage.open("r+b" if stage.exists() else "w+b") as writer:
        writer.truncate(size)
        book = RangeLedger(ledger, writer.fileno(), size, done, prefixes)
        log(
            f"begin file={dest.name} resume={len(done)}/{len(expected)} "
            f"prefixes={len(prefixes)} block={BLOCK} request={REQUEST_BYTES} workers={WORKERS}"
        )
        remaining = iter(
            start for start in [expected[-1], *expected[:-1]] if start not in done
        )
        with concurrent.futures.ThreadPoolExecutor(WORKERS) as pool:
            pending = set()
            try:
                while True:
                    while len(pending) < WORKERS:
                        start = next(remaining, None)
                        if start is None:
                            break
                        pending.add(pool.submit(fetch_block, url, book, start))
                    if not pending:
                        break
                    finished, pending = concurrent.futures.wait(
                        pending, return_when=concurrent.futures.FIRST_COMPLETED
                    )
                    for job in finished:
                        job.result()
            finally:
                book.stop.set()
                for job in pending:
                    job.cancel()
    if len(done) != len(expected):
        raise ValueError("incomplete range ledger")
    return stage


def small(url, dest, size):
    def fetch():
        # Separate source URL from other, range-limited queries for the same file.
        with remote(url + "?full_download=1") as resp:
            if resp.status != 200:
                raise ValueError(f"unexpected HTTP status {resp.status}")
            data = resp.read(size + 1)
            if len(data) != size:
                raise ValueError(f"expected {size} bytes, received {len(data)}")
            return data

    stage = dest.with_name(dest.name + ".part")
    atomic(stage, retry(fetch, dest.name))
    return stage


def acquire(metadata_only):
    CACHE.mkdir(parents=True, exist_ok=True)
    with (CACHE / "acquisition.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        record_metadata()
        for name, (size, expected_md5, expected_sha) in FILES.items():
            is_audio = name == "soundscape_data.zip"
            if metadata_only and is_audio:
                continue
            dest = CACHE / name
            url = f"{RECORD}/files/{name}/content"
            if dest.exists():
                stage = dest
            elif is_audio:
                stage = large(url, dest, size)
            else:
                stage = small(url, dest, size)
            if stage.stat().st_size != size or digest(stage) != (
                expected_md5,
                expected_sha,
            ):
                raise ValueError(f"Published file integrity check failed: {name}")
            if stage != dest:
                stage.replace(dest)
            if is_audio:
                dest.with_name(name + ".parts.json").unlink(missing_ok=True)
            log(f"verified {name} bytes={size} sha256={expected_sha}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DATA_DIR)
    parser.add_argument(
        "--metadata-only",
        action="store_true",
        help="Download the four small source files.",
    )
    args = parser.parse_args()
    CACHE = args.output.resolve()
    try:
        acquire(args.metadata_only)
    except Exception as error:
        if CACHE.is_dir():
            log(f"Acquisition stopped: {error}")
        sys.exit(1)
