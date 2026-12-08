# Study design and analysis

## Population and reference

The population consists of complete, non-overlapping 10-second windows cut from the start of each recording in Zenodo release 7078499 v1. Windows stay within their source recording. The analysis uses sample counts from decoded 32 kHz, mono, 16-bit FLAC, with 320,000 samples per complete window. Remainders are recorded as short tails. The window IDs keep the source recording ID and a zero-based window index. The date used for deletion is the recording date in Hawaiʻi Standard Time (UTC−10).

A window contains a species when an expert annotation for that species has a positive-duration intersection with the window. Endpoint contact and zero-duration rows therefore contribute zero. Multiple calls of the same species in one window contribute a single presence. For annotations that extend beyond the decoded recording, the reference uses the intersection with its actual duration. Windows without positive annotations remain in the denominator. [Window and annotation artifact definitions](data.md)

## Budget and stratification

For each population of size $N$, both strategies select $K=\lfloor N/10\rfloor$ distinct windows per draw. The unit is 10 seconds of listening per window. The full archive uses $N=18{,}070$ and $K=1{,}807$. Site-level results use the windows allocated to that site within this same draw.

Strata are the intersections of site and half-open three-hour local clock bins, assigned by each window's start time. Hamilton's largest remainder rule assigns integer counts from $KN_h/N$, where $N_h$ denotes the number of eligible windows in stratum $h$. Ties use ascending site and earliest bin. If a nonempty stratum receives zero windows, the earliest such stratum is joined to its nearest nonempty time group within the site, with ties going to the earlier group. Allocation then repeats. Every nonempty stratum in the complete and deleted-day archives received a positive allocation without merging.

## Sampling strategies

1. **Stratified random sampling.** A PCG64 permutation selects the required number of windows without replacement within each stratum. Candidate IDs are sorted. The seed is derived from the first 16 bytes of SHA-256 of the ASCII string `seed|site|bin-indices`, read as a little-endian integer.
2. **Within-stratum farthest-point sampling.** Starting from the first window in the paired random permutation, iteratively select the candidate that maximizes its minimum squared Euclidean distance to a previously selected window. Ties use the first fixed window ID.

Farthest-point sampling uses audio descriptors that are computed and stored before scoring. For each window, an unpadded short-time Fourier transform uses a periodic Hann window of 1,024 samples with a 512-sample hop. The power is divided by the squared window sum and averaged in 16 unit-sum triangular mel bands spanning 100–14,000 Hz. Band power is floored at $10^{-12}$ and transformed to decibels. The temporal mean and population variance in each band, divided by fixed scales of 20 dB and 400 dB², give a 32-component descriptor. Distances use float64 arithmetic on the stored float32 vectors. The audio features, site/time metadata and fixed seed list determine the selections. [Complete configuration and 100 seeds](../config/analysis.json)

## Discovery, estimation and paired differences

Discovery is the number of distinct annotated species present in the selected windows. The reference $p_s$ is the proportion of all eligible windows in a population containing species $s$. For both strategies the estimator is

$$
\widehat p_s = \sum_{h} \frac{N_h}{N} \frac{1}{n_h} \sum_{i \in A_h} y_{is},
$$

where $A_h$ contains the $n_h$ selected windows in stratum $h$ and $y_{is}$ is the binary presence indicator. The same formula uses site-specific weights for a site's results. For stratified random sampling, stratified weighting has a probability-sampling interpretation. For the farthest-point design, it measures the error from using these deliberately selected windows as if their stratum means were representative.

Mean absolute error is the mean of $|\widehat p_s-p_s|$ over the same 27 species in every population and site. The signed error is $\widehat p_s-p_s$. Relative error divides the signed error by $p_s$ for positive references. Zero references have separate records for the estimate and absolute error and a blank relative error. The seven rare species have a positive full-archive reference at or below the linear first quartile (45.5 positive windows). The other 20 species form the common group. This split is fixed for all sites and deletions. Group summaries take within-draw medians across species, then medians across the 100 draws. Relative-error medians use the species with positive reference in that scope.

Each difference is the farthest-point value minus the random value for the same seed. The empirical central 95% interval describes the draw-to-draw spread. The t-based 95% Monte Carlo interval describes the precision of the mean over seeds conditional on the fixed archive. The plotted site estimates and the seed intervals pertain to this archive.

## Leave-one-site-day-out sensitivity

Each of the 61 analyses removes all recordings from one site on one local recording date, keeping the original IDs of the remaining windows. The retained windows determine the reference proportions, size, budget and integer quotas. Both strategies are reapplied with the same 100 seeds and feature parameters. The sensitivity range is the minimum and maximum of the paired mean differences across deletions. Both endpoint dates and the 62 population definitions are available in the [scenario table](../artifacts/selection/scenarios.csv) and [paired contrasts](../artifacts/scores/paired_contrasts.csv).
