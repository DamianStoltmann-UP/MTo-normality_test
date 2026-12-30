SUPPLEMENTARY MATERIAL
A Parameterized Torabi Goodness-of-Fit Test for Normality:
Power Comparisons in Small Samples and Econometric Applications

1. Simulation results
power_n10.csv and power_n20.csv: normalized versions of the original power tables supplied by the author. Each file contains 330 alternative configurations and one Gaussian control row, with the 24 test columns. The original source reports 1,000,000 null replications and 100,000 alternative replications at a significance level of 0.05. Alternative labels are preserved exactly. The final index is interpreted as the reported density-overlap label M; the unusually small labels in family B merit confirmation against the original generator. The original random generation code and full distribution parameters have not been supplied.
alternative_configurations.csv: the 330 alternative identifiers, family, structural group and reported overlap label.
mean_power_and_joint_maxima.csv: numerical summaries for both sample sizes, counting all ties at the maximum.
mean_power_by_group.csv: mean power by structural group.
verify_results.py: reproduces these summaries and validates the empirical decisions, recalibration and file checksums.
verification_log.txt: output of the checks.

2. Empirical illustration
empirical_test_results.csv: all 432 observed statistics, critical values, rejection tails, decisions, calibration types, replications and seeds (reject = 1).
empirical_sample_summary.csv: sample counts, adjusted skewness and excess, rejection totals and model diagnostics.
empirical_test_vectors.csv: vectors directly subjected to the tests (including residuals).
independent_calibration.csv: independent 1,000,000-replication calibration for USArrests, cars and ToothGrowth. All 72 decisions are unchanged.
rdata/: 18 source CSV snapshots from Rdatasets, 17 from R package datasets and one (Grunfeld) from package plm.
source_sha256.csv: SHA-256 checksums of the source snapshots.
empirical_analysis.py: complete Python implementation of the empirical calibration and tests.
check_thresholds.py: repeats the independent calibration.

3. Reproduction
Python 3.12.16; NumPy 2.3.5; pandas 2.2.3; SciPy 1.17.0.

Run in this supplementary directory:
python verify_results.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python empirical_analysis.py --reps 1000000 --jobs 5
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check_thresholds.py

The second and third commands can be computationally intensive and will overwrite the empirical CSV outputs. The source definitions of the 330 alternative distributions and original Monte Carlo code are required to independently regenerate the original power simulations. The empirical illustration is independently implemented; exact correspondence with the original benchmark code must be verified before publication.

Sources:
https://vincentarelbundock.github.io/Rdatasets/
https://cloud.r-project.org/doc/manuals/r-devel/packages/datasets/refman/datasets.html
https://search.r-project.org/CRAN/refmans/plm/html/Grunfeld.html
