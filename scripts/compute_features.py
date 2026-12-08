"""Extract fixed log-mel band moments from the archived PCM without scoring inputs."""

import hashlib
import io
import json
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

import av
import numpy as np
from scipy.fft import rfft
from scipy.signal.windows import hann

from common import (
    DESIGN,
    POPULATION_DIR,
    RAW_AUDIO,
    ANALYSIS_DIR,
    atomic,
    read_csv,
    save_json,
    sha,
    write_csv,
)

FEATURES = ANALYSIS_DIR / "features"
CFG = json.loads(DESIGN.read_text())
F = CFG["feature"]


def filterbank():
    n = F["nfft"]
    freq = np.fft.rfftfreq(n, 1 / F["rate"])
    mel = lambda hz: 2595 * np.log10(1 + hz / 700)
    m = np.linspace(mel(F["fmin"]), mel(F["fmax"]), F["bands"] + 2)
    hz = 700 * (10 ** (m / 2595) - 1)
    band = []
    for lo, mid, hi in zip(hz, hz[1:], hz[2:]):
        tri = np.maximum(
            0, np.minimum((freq - lo) / (mid - lo), (hi - freq) / (hi - mid))
        )
        band.append(tri / tri.sum())
    return np.ascontiguousarray(np.array(band, dtype=np.float32).T)


BANK = filterbank()
HANN = hann(F["nfft"], sym=False).astype(np.float32)
DENOM = np.float32(np.sum(HANN, dtype=np.float64) ** 2)


def decode(encoded, audit, expected_frames):
    blocks = []
    with av.open(io.BytesIO(encoded), format="flac") as inp:
        stream = inp.streams.audio[0]
        ctx = stream.codec_context
        ctx.options = {"err_detect": "crccheck+explode"}
        ctx.open()
        if ctx.options:
            raise ValueError("Unsupported decoding settings")
        for frame in inp.decode(stream):
            if (
                frame.is_corrupt
                or frame.format.name != "s16"
                or len(frame.layout.channels) != 1
                or frame.sample_rate != F["rate"]
            ):
                raise ValueError("Invalid decoded audio frame")
            blocks.append(
                bytes(memoryview(frame.planes[0]).cast("B")[: frame.samples * 2])
            )
    pcm = b"".join(blocks)
    if len(pcm) != expected_frames * 2 or hashlib.sha256(pcm).hexdigest() != audit:
        raise ValueError("Decoded PCM differs from reference PCM")
    return np.frombuffer(pcm, dtype="<i2")


def features_for(pcm, nwin):
    win = F["seconds"] * F["rate"]
    x = pcm[: nwin * win].reshape(nwin, win)
    result = np.empty((nwin, 2 * F["bands"]), dtype=np.float32)
    for i in range(0, nwin, 2):
        pair = x[i : i + 2].astype(np.float32) / np.float32(32768)
        frames = np.lib.stride_tricks.sliding_window_view(pair, F["nfft"], axis=1)[
            :, :: F["hop"]
        ]
        spec = rfft(frames * HANN, axis=-1, workers=1)
        power = (spec.real**2 + spec.imag**2) / DENOM
        db = 10 * np.log10(np.maximum(power @ BANK, np.float32(1e-12)))
        result[i : i + 2] = np.concatenate(
            [
                db.mean(axis=1, dtype=np.float64) / F["mean_scale_db"],
                db.var(axis=1, dtype=np.float64) / F["variance_scale_db2"],
            ],
            axis=1,
        )
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite descriptor")
    return result


def extract(job):
    record, audit, cache = job
    rid = record["recording_id"]
    dest = cache / (rid + ".npz")
    nwin = int(record["full_windows"])
    if dest.exists():
        with np.load(dest, allow_pickle=False) as saved:
            value = saved["features"]
            if (
                value.shape != (nwin, 2 * F["bands"])
                or saved["pcm"].item() != audit["decoded_pcm_sha256"]
                or not np.isfinite(value).all()
            ):
                raise ValueError(f"Invalid cache for {rid}")
        return rid, value
    with zipfile.ZipFile(RAW_AUDIO) as archive:
        encoded = archive.read(audit["member"])
    pcm = decode(encoded, audit["decoded_pcm_sha256"], int(record["frames"]))
    value = features_for(pcm, nwin)
    with atomic(dest, binary=True) as target:
        np.savez(target, features=value, pcm=audit["decoded_pcm_sha256"])
    return rid, value


def main():
    if sys.byteorder != "little" or sha(RAW_AUDIO) != CFG["audio_zip_sha256"]:
        raise ValueError("Audio input identity or byte order differs")
    recordings = read_csv(POPULATION_DIR / "blind/recordings.csv")
    windows = read_csv(POPULATION_DIR / "blind/windows.csv")
    audio = {
        a["recording_id"]: {k: a[k] for k in ("member", "decoded_pcm_sha256")}
        for a in read_csv(POPULATION_DIR / "audit/audio.csv")
    }
    if set(audio) != {r["recording_id"] for r in recordings}:
        raise ValueError("Audio/recording mapping mismatch")
    from scipy import __version__ as scipy_version

    inputs = {
        p.name: sha(p)
        for p in [
            DESIGN,
            Path(__file__).resolve(),
            POPULATION_DIR / "blind/recordings.csv",
            POPULATION_DIR / "blind/windows.csv",
            POPULATION_DIR / "audit/audio.csv",
        ]
    }
    key = hashlib.sha256(
        json.dumps(
            [
                inputs,
                av.__version__,
                np.__version__,
                scipy_version,
                CFG["audio_zip_sha256"],
            ],
            sort_keys=True,
        ).encode()
    ).hexdigest()
    cache = ANALYSIS_DIR / ".cache/features" / key
    cache.mkdir(parents=True, exist_ok=True)
    jobs = [(r, audio[r["recording_id"]], cache) for r in recordings]
    data = {}
    with ProcessPoolExecutor(max_workers=4) as pool:
        for i, (rid, value) in enumerate(pool.map(extract, jobs), 1):
            data[rid] = value
            if i % 50 == 0:
                print(f"Verified features from {i} recordings", flush=True)
    begins = {
        r["recording_id"]: datetime.fromisoformat(
            r["local_date"] + "T" + r["local_time"]
        )
        for r in recordings
    }
    meta = {r["recording_id"]: r for r in recordings}
    order = [r["window_id"] for r in windows]
    if order != sorted(set(order)) or len(order) != sum(
        v.shape[0] for v in data.values()
    ):
        raise ValueError("Canonical blind window order is incomplete or duplicated")
    index, vectors = [], []
    for idx, w in enumerate(windows):
        rid, start = w["recording_id"], int(w["start_s"])
        if start % 10 or int(w["end_s"]) != start + 10:
            raise ValueError("Unexpected window boundary")
        bin_id = (begins[rid] + timedelta(seconds=start)).hour // CFG["hour_bin_width"]
        index.append(
            [
                idx,
                w["window_id"],
                rid,
                meta[rid]["site"],
                meta[rid]["local_date"],
                bin_id,
                start,
            ]
        )
        vectors.append(data[rid][start // 10])
    write_csv(
        FEATURES / "window_index.csv",
        [
            "index",
            "window_id",
            "recording_id",
            "site",
            "local_date",
            "time_bin",
            "start_s",
        ],
        index,
    )
    matrix = np.stack(vectors)
    with atomic(FEATURES / "features.npy", binary=True) as f:
        np.save(f, matrix, allow_pickle=False)
    save_json(
        FEATURES / "metadata.json",
        {
            "shape": list(matrix.shape),
            "dtype": str(matrix.dtype),
            "verified_pcm_recordings": len(data),
            "cache_key": key,
            "input_sha256": inputs,
            "audio_zip_sha256": CFG["audio_zip_sha256"],
            "numpy": np.__version__,
            "scipy": scipy_version,
            "pyav": av.__version__,
            "libavcodec": av.library_versions["libavcodec"],
        },
    )
    print(
        f"Features {matrix.shape}, {len(data)} reference PCM digests verified",
        flush=True,
    )


if __name__ == "__main__":
    main()
