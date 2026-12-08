# Bird-species discovery and occurrence estimation under a fixed listening budget

An empirical comparison of proportionally stratified random sampling and within-stratum farthest-point sampling in expert-annotated soundscapes from Hawaiʻi Island.

The archive contains **18,070 complete 10-second windows** from 635 recordings at four sites. Each strategy received **1,807 windows per draw** (10% of eligible audio, equivalent to 5 h 1 min 10 s of listening). The comparison used 100 paired random seeds.

| Strategy | Mean species discovered | Mean absolute error (percentage points) |
| --- | ---: | ---: |
| Stratified random | 23.35 | 0.242 |
| Within-stratum farthest point | 23.34 | 1.082 |

The discovery counts were similar. Farthest-point sampling produced higher occurrence-proportion error in every paired draw of the complete archive and the 61 leave-one-site-day-out analyses (6,200 paired draws). These measurements describe the four-site archive, whose recordings were prescreened for target calls.

![Discovery versus occurrence-proportion error for the archive and each site](figures/budget_tradeoff.png)

[Results and limitations](docs/results.md) · [Methods](docs/methods.md) · [中文概览](README.zh-CN.md)

## Reproduce from the included features

Use Python 3.11 on 64-bit Linux. The feature matrix, sample IDs, reference labels, and all result arrays are included.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-analysis.txt
python scripts/verify_artifacts.py
python scripts/reproduce.py --output build/replay
```

For a complete rebuild from the original recordings and annotation tables, follow the [reproduction guide](docs/reproduction.md). The [validation notes](docs/validation.md) describe the independent calculation and its coverage.

## Repository contents

| Path | Contents |
| --- | --- |
| [config](config) | Fixed seeds, signal-processing parameters and analysis rules |
| [data](data) | Source checksums, attribution and the 27-species vocabulary |
| [artifacts](artifacts) | Population inventory, window labels, features, selections, estimates and validation evidence |
| [scripts](scripts) | Data acquisition, population construction, sampling, scoring and replay programs |
| [figures](figures) | Raster and vector versions of the results figure |
| [docs](docs) | Study design, results, artifact definitions and reproduction instructions |


## Verification coverage

The automated replay starts from the distributed acoustic features and rebuilds selections and scores. The full replay starts from the five publisher files and rebuilds the audio inventory, features, labels, and estimates. [Reproduction](docs/reproduction.md)

## Citation and reuse

Cite the original [Hawaiʻi soundscape dataset](https://doi.org/10.5281/zenodo.7078499) alongside the software when using the data or its adaptations. Cite the [exact release](https://github.com/chenyl-cloud/ecoacoustic-budget-sampling/releases/tag/v1.0.1) using the [citation metadata](CITATION.cff). See the [software and research artifact notices](NOTICE.md) for source attribution and applicable licenses.
