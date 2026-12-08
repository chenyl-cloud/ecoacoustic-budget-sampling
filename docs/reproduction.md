# Reproducing the published analysis

The analysis targets 64-bit little-endian Linux with Python 3.11. The exact numerical dependencies are listed in [requirements-analysis.txt](../requirements-analysis.txt). The original runtime used Ubuntu 22.04. Perform each replay in a new output directory to keep generated files distinct from the archive.

## Verify and replay from archived features

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-analysis.txt
python scripts/verify_artifacts.py
python scripts/reproduce.py --output build/replay
```

The replay rebuilds the complete-archive and 61 site-day-deletion selections with the specified features and seeds, then recomputes scores against the included expert-label reference. It compares integer indices and detections exactly. It compares floating-point estimates and tabular statistics with absolute tolerance 5 × 10⁻¹². Compressed tables are compared by contents if their compression differs. The program also checks the exact budgets, within-draw uniqueness, deleted-window exclusion, shared starting windows, and zero-reference handling. CI runs this mode from a fresh checkout.

## Rebuild from the original audio and annotations

Install a reference FLAC executable and make it available on `PATH`. The original decode used FLAC 1.3.3 and PyAV 18.1.0 with libavcodec 62.28.102. For an existing decoder outside `PATH`, set `ECO_FLAC` to its executable. The data source archive occupies approximately 5.8 GB. Allow additional space for a download in progress and generated artifacts.

```bash
python scripts/fetch_data.py --output data/raw
python scripts/verify_artifacts.py --data-dir data/raw
python scripts/reproduce.py --from-audio data/raw --output build/replay-audio
```

The downloader resumes recorded audio byte ranges. You can also supply the five original publisher files in a directory of your choice. Each file is verified by size, MD5 and SHA-256 before analysis. The full replay regenerates and compares the recording and window populations, the eight reference outputs, the features and all selections and scores. It verifies decoded audio against the archived PCM fingerprints and compares descriptors with absolute tolerance 5 × 10⁻⁶. Selections are expected to match exactly with the pinned environment. [Publisher manifest](../data/source.json) · [Original dataset](https://doi.org/10.5281/zenodo.7078499)

The two selectors run before opening the expert reference for scoring. Audio feature extraction and selection use only the recording inventory, window inventory, decoded audio and fixed configuration. The expert reference is constructed and read in separate programs.

## Regenerate the English figure

```bash
python -m pip install -r requirements-figures.txt
python scripts/plot_results.py --output build/figures
```

This command reads the bundled result tables and writes PNG and vector PDF. The repository also provides the publication's original Chinese rendering. [Figure and caption](results.md)
