# Supplementary material

This directory contains the archived results and replication code for the final 285-alternative design. The results are **not** based on independently regenerated power frequencies.

## Simulation

- `power_n10.csv`, `power_n20.csv`, `power_n30.csv`, `power_n40.csv`, `power_n50.csv`, `power_n75.csv`, `power_n100.csv`, `power_n150.csv`, and `power_n200.csv`: each contains 286 rows (one control and 285 alternatives) and 24 frequency columns. A frequency is between 0 and 1, not a percentage. All values are the archived four-decimal results.
- `alternative_configurations.csv`: unique IDs, family, original intended structural group, nominal similarity label `M_lab`, exact R generating function, and comma-separated parameters in R call order. The sample-size parameter `n` is omitted from the parameter vector.
- `test_name_map.csv`: original R identifiers and manuscript abbreviations; upper versus lower rejection-tail conventions.
- The full-precision archive of critical values is one level above this folder, in `critical_values_cache_MTo.csv`. The paper multiplies MTo critical values by 10^6 for readability; the cache stores unscaled values on the original R statistic scale. SW and SF values in that cache are critical values for 1-W and 1-W', respectively.
- `mean_power_and_joint_maxima.csv`: means and joint-maximum counts for every test and sample size. All tests tied at the largest recorded frequency receive one count.
- `mean_power_by_group.csv`, `mean_power_by_family.csv`, `mean_power_by_similarity_label.csv`: arithmetic means giving equal weight to each retained configuration within the corresponding subset.
- `primary_mean_power.csv`, `primary_mean_by_family.csv`, `primary_mean_by_similarity_label.csv`: equal weights for the five primary sample sizes (10, 20, 30, 40, 50), computed from the within-size means.
- `best_mean_by_n.csv`: highest Torabi mean and highest benchmark mean at each sample size, with a gap in percentage points (benchmark minus Torabi).
- `group_gap_percentage_points.csv`: best Torabi minus best benchmark group means in percentage points. Positive values indicate a larger recorded Torabi group mean.
- `gaussian_size_checks.csv`: null rejection frequencies, excluded from every power summary.
- `verify_results.py`: checks the design and independently recomputes all numerical summaries above, also verifying empirical decisions and source checksums. Run from the repository root with `python supplementary_material/verify_results.py`. Use `--write` to recreate the summary tables. `verification_log.txt` records a successful completed run.

The means in CSV files retain more digits for exact summary reproduction. Round them to four decimals for manuscript display. The extra digits are arithmetic precision of aggregated archived frequencies, not increased Monte Carlo precision.

## Empirical illustration

- `rdata/`: 18 source CSV snapshots from the public [Rdatasets collection](https://vincentarelbundock.github.io/Rdatasets/) and originating R packages.
- `source_sha256.csv`: SHA-256 digests of the source CSV snapshots.
- `empirical_test_vectors.csv`: observations or fitted residuals used in each diagnostic.
- `empirical_sample_summary.csv`: sample sizes, case types, descriptive moments, rejections.
- `empirical_test_results.csv`: 18 × 24 = 432 diagnostics, including observed statistics, model-appropriate critical values, tail, decision, calibration method, replication count and seed.
- `independent_calibration.csv`: 72 independent calibration checks on three datasets.
- `empirical_analysis.py`: reconstructs the vectors, statistics and Gaussian reference calibration, with 1 million replications in the reported analysis.
- `check_thresholds.py`: repeats calibration independently for USArrests, cars and ToothGrowth.
- In the empirical CSVs, older labels `Watson` and `Kuiper` correspond to WAT and KUI; KS-LF corresponds to KS–LF. Unlike the upper-tail transformed R statistics, the empirical SW and SF columns use the conventional statistics W and W' with lower-tail rejection.

## Reproduce the empirical calculation

Python 3.12 with dependencies listed in `requirements.txt`. From the repository root:

```bash
python -m pip install -r supplementary_material/requirements.txt
python supplementary_material/verify_results.py
```

Optional full reruns, ideally in a separate clone to avoid overwriting the archived empirical files:

```bash
python supplementary_material/empirical_analysis.py --reps 1000000 --jobs 4
python supplementary_material/check_thresholds.py
```

The empirical calculation is independent of the R power simulation; i.i.d. samples, OLS residuals and fitted AR(1) residuals are calibrated using the corresponding Gaussian null design. The recorded decisions are descriptive, not estimates of test power.

## Optional provenance audit

The original unfiltered text export and cache are not included. Authors or reviewers who have these source files can verify the exact decimal equality of the 61,776 recorded frequencies and all 216 retained critical values:

```bash
python supplementary_material/compare_original.py "path/to/Analizy MTo.txt" "path/to/original_critical_values_cache_MTo.csv"
```

The successful comparison with the author's originals, original source-file SHA-256 digests, and manuscript-table audit are recorded in `archive_provenance.txt`.
