# Results from the four-site archive

## Recording and window coverage

All 635 recordings contributed to the analysis. The 18,070 complete windows include 3,325 windows without positive annotations for any listed species. All 27 species were represented in complete windows. There were 2,479.712 seconds of short tails in total. For S03, each of the 61 recordings lasted approximately 59.989 seconds, yielding five complete windows per recording and leaving 16.65% of the site's audio in short tails.

| Site | Recordings | Local recording days | Decoded minutes | Complete-window minutes | Tail seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| S01 | 415 | 20 | 2,075.00 | 2,067.83 | 430.27 |
| S02 | 141 | 13 | 755.00 | 734.00 | 1,260.28 |
| S03 | 61 | 23 | 60.99 | 50.83 | 609.32 |
| S04 | 18 | 5 | 162.00 | 159.00 | 179.85 |

[Site-level inventory](../artifacts/population/audit/audio_by_site.csv) · [Annotation and tail summary](../artifacts/population/reference/summary.json)

## Discovery and occurrence-proportion error

| Scope | Windows per draw | Random discovery | Farthest-point discovery | Random MAE (pp) | Farthest-point MAE (pp) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Complete archive | 1,807 | 23.35 | 23.34 | 0.242 | 1.082 |
| S01 | 1,240 | 17.38 | 17.41 | 0.219 | 1.270 |
| S02 | 441 | 12.30 | 12.12 | 0.464 | 0.787 |
| S03 | 31 | 2.00 | 2.00 | 0.467 | 1.942 |
| S04 | 95 | 1.00 | 1.00 | 0.113 | 0.554 |

The full-archive mean paired difference was **−0.01 species**. The central 95% of single-draw differences lay between −3 and +3 species. The 95% Monte Carlo interval for the mean was **−0.27 to +0.25 species**, which places the upper bound for a mean gain near a quarter of a species under the fixed design. The mean paired MAE difference was **+0.841 percentage points** (95% Monte Carlo interval **+0.829 to +0.852**). Farthest-point sampling had higher MAE in all 100 full-archive draws.

![Joint distribution of discovery and occurrence-proportion error](../figures/budget_tradeoff.png)

**Figure 1.** The two strategies discovered similar numbers of species, and farthest-point selections had higher MAE. Points represent draws or their site-specific subsets. Horizontal offsets of ±0.07 species separate markers at the same integer count. The five scope panels use the same MAE scale. The last panel shows the per-seed farthest-point minus random differences and their mean. [Vector figure](../figures/budget_tradeoff.pdf) · [Paired contrasts](../artifacts/scores/paired_contrasts.csv)

## Species-level effects

Erckel's Francolin (`ercfra`) had the largest between-strategy difference in mean signed error, the fixed criterion for the representative example. It occurred in 1,671 complete windows (9.25%). The mean estimates were **9.19%** under random sampling and **15.55%** under farthest-point sampling. Each strategy detected it in every full-archive draw. The farthest-point mean estimate exceeded the reference by 6.30 percentage points.

| Frozen group | Random signed error (pp) | Farthest signed error (pp) | Random relative error | Farthest relative error |
| --- | ---: | ---: | ---: | ---: |
| Rare | −0.0111 | −0.0055 | −100.00% | −100.00% |
| Common | −0.0078 | +0.1853 | −0.25% | +10.36% |

The table reports medians of per-draw group medians. Four taxa occurred in three or fewer windows. In random and farthest-point draws, respectively, Hawaiian Goose (`hawgoo`, one positive window) appeared in 9 and 1 rounds, Black Francolin (`blkfra`, two windows) in 24 and 25, Common Waxbill (`comwax`, three windows) in 31 and 13, and Kalij Pheasant (`kalphe`, three windows) in 32 and 13. The observations for these species are too sparse to establish a transferable species-level discovery advantage. [Species-level statistics](../artifacts/scores/full_species.csv) · [Group summaries](../artifacts/scores/group_summary.csv)

## Deletion sensitivity and computational cost

All 61 site-day deletions retained four sites and allowed an integer budget between 1,699 and 1,806 windows. The population-level mean discovery difference ranged from **−0.60 to +0.70 species**. The mean MAE difference remained positive, from **+0.768 to +0.945 percentage points**. Across the complete archive and all deletions, every one of the 6,200 paired draws had larger MAE for farthest-point sampling. Three deletions reduced a full-scope species reference to zero. The corresponding estimates and absolute errors are zero, and relative errors are empty. [Per-deletion means and intervals](../artifacts/scores/paired_contrasts.csv) · [Per-seed extrema](../artifacts/scores/sensitivity_by_seed.csv) · [Zero-reference records](../artifacts/scores/zero_reference.csv.gz)

| Operation | CPU time (s) | Elapsed time (s) |
| --- | ---: | ---: |
| Audio decoding, PCM verification and feature extraction | 121.22 | 33.33 |
| Selection for both strategies across all populations | 21.81 | 13.60 |
| Scoring | 3.78 | 3.95 |

The complete-archive listening equivalent was 5 h 1 min 10 s per strategy per draw. The experiment evaluated the selected windows against existing annotations. [Resource measurements](../artifacts/processing_cost.csv)

## Scope of inference

The source dataset was prescreened for target calls before expert annotation. The estimand is the proportion of eligible 10-second archive windows with an annotated call. Independent field sampling that includes periods without target sounds would be necessary for inference to broader field occurrence. The four sites and the date deletions characterize heterogeneity within the archive. Repeated seeds quantify Monte Carlo variation under the specified designs. [Source dataset and protocol](https://doi.org/10.5281/zenodo.7078499)
