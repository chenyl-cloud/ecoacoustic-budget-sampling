# Data provenance and artifact guide

## Source and attribution

Amanda Navine, Stefan Kahl, Ann Tanimoto-Johnson, Holger Klinck, and Patrick Hart released *A collection of fully-annotated soundscape recordings from the Island of Hawai'i*, version 1 (2022), under CC BY 4.0. The copies and adaptations derived from the source include the species vocabulary, recording and window inventory, annotation-to-window mapping, binary labels, features and derived result tables. The study adds the windowing, feature extraction, sampling and analysis described in the methods. The source data license applies to the dataset and its adaptations. The original analysis software is available under MIT. [Software and data notices](../NOTICE.md) [Dataset DOI](https://doi.org/10.5281/zenodo.7078499) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Software citation](../CITATION.cff)

Obtain audio, annotation boxes and recording-site metadata from the publisher. This repository includes the published species vocabulary and the study's derived artifacts. [Source version, sizes and digests](../data/source.json) · [Species vocabulary](../data/species.csv)

## Population and reference

CSV tables use UTF-8 with a header. Dates are ISO 8601 and timestamps of recordings are local to Hawaiʻi. Columns ending in `_s` measure seconds. Source decimal timestamps and integer decoded frame counts define the intersection rules.

| File | Unit and interpretation |
| --- | --- |
| [Recording inventory](../artifacts/population/blind/recordings.csv) | One row per recording ID. `frames` and `tail_frames` are decoded sample counts for the mono recording. |
| [Window inventory](../artifacts/population/blind/windows.csv) | One row per window ID and its source recording, with start and end offsets in seconds. |
| [Audio inventory](../artifacts/population/audit/audio.csv) | Original member names, compressed-source integrity evidence, decoded format, PCM digests and any second-decoder results. |
| [Site summaries](../artifacts/population/audit/audio_by_site.csv) | Recording counts, distinct local recording days, total decoded minutes, complete windows and tail seconds. |
| [Audio integrity tables](../artifacts/population/audit) | Duplicate timestamps or signals, final decoder errors and skips, first-pass diagnostics and the library versions. |
| [Window labels](../artifacts/population/reference/window_labels.csv) | One binary indicator per window and eBird species code. The row key is `window_id`. |
| [Archive reference](../artifacts/population/reference/reference.csv) and [site reference](../artifacts/population/reference/site_reference.csv) | Positive-window counts, denominators and reference proportions `p_s`. The archive table also includes event counts and taxonomy. |
| [Event-window map](../artifacts/population/reference/event_windows.csv) | Original annotation row, clipped time range and first/last complete windows affected. |
| [Annotation audit](../artifacts/population/reference/annotation_audit.csv) | Boundary corrections, zero-duration boxes and repeated source rows. Row numbering includes the header as line 1. |
| [Tail events](../artifacts/population/reference/tail_events.csv) and [tail inventory](../artifacts/population/reference/tail_recordings.csv) | Event intersections with the tail and decoded tail lengths. Overlapping source boxes can contribute multiple times to `sum_event_tail_s`. |

The original acquisition combined byte ranges from the publisher with selected mirror audio members. The final archive matched the publisher's complete byte count and MD5. The acquisition range ledger identifies every contributed region and validates the resulting archive identity independently of hosting. The reproduction command uses the versioned Zenodo source directly. [Acquisition range provenance](../artifacts/population/audit/acquisition_ranges.json)

## Features, selections and scores

| File | Unit and interpretation |
| --- | --- |
| [Feature matrix](../artifacts/features/features.npy) and [window index](../artifacts/features/window_index.csv) | 18,070 rows by 32 float32 values. The index maps each zero-based row to a fixed window ID and its site, local recording date and start-time bin. Columns 0–15 are scaled band means, and columns 16–31 are scaled band variances. |
| [Scenarios](../artifacts/selection/scenarios.csv) | One row per population. `full` identifies the complete archive. `drop_<site>_<date>` identifies a single deleted site day. `N` is the eligible window count and `K` is the integer budget for each draw. |
| [Stratum quotas](../artifacts/selection/quotas.csv) | One row per population and stratum. `bins` lists zero-based three-hour bins, with multiple bins comma-delimited. `N_h` is the stratum population and `n_h` its per-draw selection quota. |
| [Full-archive IDs](../artifacts/selection/full_window_ids.csv.gz) | Explicit method, seed and window ID for every full-archive selection. |
| [Selection arrays](../artifacts/selection/draws) | One NPZ per population with arrays `random` and `farthest` of shape `(100, K)`. Values index the common window table. Rows follow the fixed seed list. Columns concatenate strata in site and bin order, then keep each strategy's selection order within each stratum. |
| [Estimate arrays](../artifacts/scores/draw_estimates) | NPZ arrays `estimated` and `detected` have axes scope, method, seed, species. `reference_counts` has axes scope and species. `N` and `K` index scopes. The exact order is in the [score metadata](../artifacts/scores/metadata.json). |
| [Draw metrics](../artifacts/scores/draw_metrics.csv.gz) | One row per population, scope, strategy and seed. `discovered` counts species, `MAE` averages absolute proportion error across 27 species, and the four group fields hold median signed and relative error for rare and common species. |
| [Paired contrasts](../artifacts/scores/paired_contrasts.csv) | Means for both methods by population and scope. Each `*_delta` is a farthest-minus-random mean difference, `*_q025` and `*_q975` describe the empirical draw quantiles, and `*_mean_mc_lo` and `*_mean_mc_hi` bound the t-based Monte Carlo interval for the paired mean. |
| [Species statistics](../artifacts/scores/species_statistics.csv.gz) | One row per population, scope, strategy and species, with source counts, reference, mean estimate, signed/absolute/relative error measures and discovery rate across seeds. [Full-archive extracts](../artifacts/scores/full_species.csv) include the complete archive and its four sites. |
| [Frozen species groups](../artifacts/scores/frozen_species_groups.csv) and [group summaries](../artifacts/scores/group_summary.csv) | Quartile-derived species groups and medians across each draw's species-group medians. |
| [Zero-reference results](../artifacts/scores/zero_reference.csv.gz) | Mean and maximum estimate and absolute error for every zero-reference species and strategy. Relative error is undefined for these rows and stays empty in the combined table. |
| [Sensitivity by seed](../artifacts/scores/sensitivity_by_seed.csv) | For each seed, the minimum and maximum paired differences across the 61 deletions. |
| [Execution metadata](../artifacts/execution.json) and [resource measurements](../artifacts/processing_cost.csv) | Recorded environment, timestamps, CPU and elapsed seconds, and peak resident memory in KiB. |

Proportions and absolute errors are stored as fractions in [0, 1]. Signed errors are fractions in [−1, +1]. Multiply these errors by 100 to report percentage points. Relative errors divide by the positive reference and may exceed 1 in magnitude. Missing relative results use an empty CSV field.
