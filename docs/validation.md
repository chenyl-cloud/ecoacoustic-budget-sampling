# Independent validation

## Audio and reference

A separate implementation checked the sizes and source hashes of the five original files, decoded all 635 audio members, recomputed the decoded frame counts and window boundaries, and rebuilt the binary label matrix from the original annotation intervals using rational arithmetic. All 487,890 window-by-species cells and 135 archive/site reference proportions agreed. [Population validation record](../artifacts/validation/independent_population.json)

The source ZIP passed the publisher's checksum. In the initial decode, 77 member files had differing PCM MD5 values between their STREAMINFO blocks and decoded samples. The analysis retained these files because their decoded counts agreed with the headers and reference FLAC and a second decoder agreed on the PCM MD5 and SHA-256 for every affected file. Frame-level CRC checks in the second decoder passed, and those PCM records contained nonzero acoustic signals. [Decode diagnostics](../artifacts/population/audit/initial_decode_errors.csv) · [Per-file digests](../artifacts/population/audit/audio.csv)

The reference independently reconciled 59,583 source rows, including 196 zero-duration rows, four exact repeat rows and 51 intervals ending slightly beyond the decoded audio. The interval calculation also checked 1,370 annotations touching a 10-second boundary. No species was observed exclusively in a discarded short tail. [Reference metadata](../artifacts/population/reference/summary.json)

## Feature, selection and scoring checks

Independent feature extraction from 16 representative recordings (467 windows across four sites) agreed with the published features to a maximum absolute difference of 4.77 × 10⁻⁷. The selection check independently replayed all 80,600 random stratum permutations and 221,816 farthest-point selections. The farthest-point coverage included the full set of complete-archive paths and the first and last seeds for the distinct deleted-day candidate sets. The archived scoring recomputation covered 1,674,000 occurrence estimates, 62,000 draw/scope metric rows, 310 paired contrasts, 16,740 species summary rows and 8,330 zero-reference records. The largest absolute difference for a species estimate was 2.78 × 10⁻¹⁶. [Independent analysis record](../artifacts/validation/independent_analysis.json)

The release replay recomputes every selection and score and compares the saved arrays and tables to the archived outputs. It also recalculates weighted scores directly from the published IDs and conditions, using a separate array calculation. [Per-draw verification coverage](../artifacts/validation/scoring_checks.json) · [Reproduction instructions](reproduction.md)
