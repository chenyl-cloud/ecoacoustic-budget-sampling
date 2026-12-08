"""Verify the PCM of one original FLAC from standard input with PyAV/libavcodec."""

import argparse
import hashlib
import json
import platform
import sys

import av


def check_pcm(source):
    if sys.byteorder != "little":
        raise ValueError("The native s16 PCM check requires a little-endian host")
    md5 = hashlib.md5()
    sha256 = hashlib.sha256()
    frames = 0
    with av.open(source, mode="r", format="flac") as container:
        if len(container.streams) != 1 or len(container.streams.audio) != 1:
            raise ValueError("Expected a single native FLAC audio stream")
        stream = container.streams.audio[0]
        codec = stream.codec_context
        if codec.name != "flac" or codec.extradata_size != 34:
            raise ValueError("Missing native FLAC STREAMINFO")
        packed = int.from_bytes(codec.extradata[10:18], "big")
        rate = packed >> 44
        channels = 1 + ((packed >> 41) & 7)
        bits = 1 + ((packed >> 36) & 31)
        header_frames = packed & ((1 << 36) - 1)
        if (rate, channels, bits) != (32000, 1, 16):
            raise ValueError("Expected 32000 Hz, one channel and 16 bits per sample")

        codec.options = {"err_detect": "crccheck+explode"}
        codec.open()
        if codec.options:
            raise ValueError(f"Decoder did not accept all options: {codec.options}")
        for packet in container.demux(stream):
            if packet.is_corrupt:
                raise ValueError("Corrupt FLAC packet")
            for frame in packet.decode():
                if (
                    frame.is_corrupt
                    or frame.format.name != "s16"
                    or frame.layout.name != "mono"
                    or frame.sample_rate != rate
                    or len(frame.planes) != 1
                    or frame.samples <= 0
                ):
                    raise ValueError("Unexpected or corrupt decoded audio frame")
                # libavcodec may align its plane allocation beyond the actual PCM.
                size = frame.samples * 2
                plane = memoryview(frame.planes[0]).cast("B")
                if len(plane) < size:
                    raise ValueError("PCM plane is shorter than its decoded samples")
                md5.update(plane[:size])
                sha256.update(plane[:size])
                frames += frame.samples
    if not frames or (header_frames and frames != header_frames):
        raise ValueError(
            f"PCM frame count {frames} conflicts with STREAMINFO {header_frames}"
        )
    return {
        "frames": frames,
        "pcm_md5": md5.hexdigest(),
        "pcm_sha256": sha256.hexdigest(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="store_true")
    if parser.parse_args().version:
        info = {
            "pyav": av.__version__,
            "libavcodec": ".".join(
                str(part) for part in av.library_versions["libavcodec"]
            ),
            "python": platform.python_version(),
        }
    else:
        info = check_pcm(sys.stdin.buffer)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
