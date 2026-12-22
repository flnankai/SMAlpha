# Higher-Order Spatial Median Tests for Alpha in High-Dimensional Factor Models

Ping Zhao and Long Feng

## Manuscript

The single LaTeX file contains the manuscript, all proofs, tables and references. Keep Figure1_Spatial_Norms_T80_v50.pdf, Figure2_Spatial_Norms_T120_v50.pdf, Figure3_Power_Comparison_T80_v50.pdf, Figure4_Power_Comparison_T120_v50.pdf, residual_kurtosis.pdf and monthly_F5_T80.pdf beside it. With a standard TeX Live installation, run the following commands from this directory.

```sh
pdflatex ET_SpatialMedian_Alpha_v50.tex
pdflatex ET_SpatialMedian_Alpha_v50.tex
pdflatex ET_SpatialMedian_Alpha_v50.tex
```

## Fixed Cauchy weights and power by sparsity

For the spatial median combination of L2, L4, L6 and Linf, the weights are (0.40, 0.25, 0.25, 0.10) in that order. They are fixed across all cells, sign draws and empirical samples. The combination of L2 and Linf keeps weights (0.50, 0.50). The alternative combination of L2 and Linf with weights (0.80, 0.20) preserves the ratio of the weights on L2 and Linf. The simulation uses the ten external procedures with the calibrations detailed below. The portfolio application applies a shared wild bootstrap.

The main experiment and the additional replication use the same designs with independent random streams. The main experiment uses 2,000 null panels per design and 1,000 alternative panels per support size, for a total of 348,000 panels. The additional sample uses 1,000 and 300, for a total of 114,000 panels. Each sign test uses 199 refitted sign draws. A common vector of weights applies to the observed row and all signed rows. Every combination has its own critical value and tie probability. The main power comparisons match the empirical null rejection rate to 5% for each test and design.

The files diagnostics/Power_by_Sparsity_v50.pdf and diagnostics/Power_Contrasts_v50.pdf report average powers by support size, paired differences and Monte Carlo uncertainty. The second file also shows all individual dense cells under heavy tails. Run the commands below in replication/ after installing requirements.txt to check the two sets of rank files and regenerate the first diagnostic.

```sh
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
python evaluate.py primary
python evaluate.py check
python weight_verify.py --spot
python weight_mc.py primary check
python power_by_sparsity.py
cd ../diagnostics
pdflatex Power_by_Sparsity_v50.tex
pdflatex Power_by_Sparsity_v50.tex
cd ../replication
```

The primary and check rank archives each contain 324 matrices of observed ranks. Divide entries by 200 to obtain wild bootstrap p-values. The columns are L2, L4, L6, Linf, the combination of L2 and Linf, the combination of all four tests and the alternative combination of L2 and Linf. The files ending in _sizes.csv, _powers.csv and _cutoffs.csv give nominal sizes, size-corrected powers and empirical critical ranks. The _summary.csv files contain averages. Each file ending in _paired.csv gives power of the combination of all four tests, comparator power, their difference, paired Monte Carlo standard error and pointwise counts. Rates are proportions. In weight_differences.csv the plotted gains are in percentage points. The OBES procedure is evaluated in the main experiment.

The support groups sparse, inter, middle and dense correspond to s in {1, 2, 3}, {4, 6, 9, 12}, {18, 24, 40} and s at least N/2. The full group is the subset s = N. The all group also includes s = 60 at N = 240. Each cell in a group receives the same weight. The heavy-tailed group pools t3 and Mix. The 1,000 paired bootstrap resamples keep all methods on each panel together, recalibrate each test and reuse the same resampled null set across support sizes in a design.

To regenerate the spatial rank archives from seeds, add --regenerate to each evaluate.py command. The primary seed indices start at zero. The additional sample starts at 280000. For optional acceleration, build the following libraries in replication/ before regenerating the panels.

```sh
c++ -O3 -std=c++11 -fPIC -shared -ffp-contract=off fast.cpp -o _fast.so
c++ -O3 -std=c++11 -fPIC -shared quantile.cpp -o _quantile.so
python check_fast.py
python check_pairscale.py
```

## Theory

Run `python theory.py` in the replication directory to evaluate the radial moment formula in Proposition 4.1 and the marginal order cutoffs in Proposition 4.2. The moment formula compares the sample sizes of least squares and the spatial median at the same norm under the assumptions in Section 4.2. The scripts for the benchmark simulations keep the original published tests and the numerical settings documented below.

## Rebuild all Monte Carlo tables and figures from the supplied scores

Run the commands below in the replication directory. The analysis was run using Python 3.12. On Windows, set the three thread limits in the environment before launching Python.

```sh
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
python report.py
python power.py
python grid_summary.py
python benchmark_gaps.py
python paired_power.py
python check_obes.py
```

- Table 1 gives the factor parameters and loading intervals used in replication/factors.py.
- Table 2 uses size.csv. Each entry is a null rejection rate at the method's own nominal 5% cutoff, with 2,000 panels. The paper displays percentages.
- Figures 1–4 use only power_corrected.csv. Figures 1 and 2 compare the four spatial median norms. Figures 3 and 4 compare spatial L2, both spatial median combinations and all ten benchmarks in the same panels. Figures 1 and 3 use (T,N) = (80,120). Figures 2 and 4 use (120,240). Rows distinguish three and five factors with AR and SAR dependence. Columns distinguish Gaussian, t3 and normal mixture errors. The script checks all support sizes before plotting. Each alternative has 1,000 independent panels. We matched the empirical null size separately in each of 24 settings and for each of 16 methods. No alternative panel enters any critical value. critical.csv contains the 384 boundaries, counts and tie probabilities.
- Tables 3 and 4 use Empirical_pvalues_v50.csv and the All rows of comparison_long.csv under replication/. The two auxiliary procedures follow the 16 main methods. The tables and the monthly decision chart appear in diagnostics/Empirical_results_v50.pdf. Figure 5 uses the residual kurtoses computed with tail_diagnostic.py. Figure 6 uses the 80-month FF5 series in monthly_plot_data.csv.

### Stored scores and calibration

main_scores.npz contains one matrix per cell in the order returned by simulate.scenarios(). Cells 00–11 and 168–179 contain the null samples. Cells 12–167 and 180–323 cover the alternatives. There are 348,000 panels. The generator indexes the longer panels first. Within each pair of power figures, the shorter panels appear first. All 16 tests use the same panel within a replication. Different settings use independent random streams. Each alternative sample is independent of the null used to calibrate it. Matrix columns follow the order in report.methods. Apart from FLY and YYX the values are nominal p-values. FLY stores the negative of the combined statistic. YYX stores the log product of the two marginal p-values. These two monotone scores avoid numerical underflow in extreme samples. report.reported_p applies the normal and chi-squared reference laws.

calibrate.py spends exactly 5% of the null sample at each boundary, averaging over ties. For example, with 2,000 panels it takes the 100th smallest score, counts all scores strictly below that boundary and allocates the remaining mass uniformly to tied scores. The same rule is applied to all alternatives for that method, design and distribution. Alternative entries can thus be fractions of a rejection. In particular the 5% matching is exact on the calibration sample, and the corrected power estimates retain Monte Carlo uncertainty from both samples.

### Supplementary summaries

- grid_means.csv gives the unweighted average of size-corrected power over all support sizes, separately by sample dimensions, factor count, dependence and law, for all 16 tests. These are descriptive summaries. The 12-point and 13-point grids differ, so compare AR with SAR at the same dimensions and factor count. The last three columns count the grid points at which the combination of all four tests is higher than, tied with or lower than XZ(5) using unrounded estimates.
- paired_XZ5.csv gives the contrast of the combination of all four spatial median tests and XZ(5) at every support size. Positive values favor the spatial median. All power values and contrasts in the CSV files are proportions. In both summary files, paired_mcse estimates the Monte Carlo standard error of the contrast using 1,000 paired bootstrap replicates. Each bootstrap replicate resamples the 2,000 null panels with replacement, estimates both critical values and tie fractions, and resamples each set of 1,000 alternative panels separately. It keeps the two tests together on each panel and uses the same resampled critical values across support sizes. The uncertainty on the grid mean is calculated from the replicate means. The summaries account for simulation variability and do not constitute simultaneous significance tests.

- benchmark_gaps.csv lists the power of the combination of all four tests minus the highest estimated power across the ten external tests at each support size. The second comparison lists LFM separately and uses the other nine tests, including the adaptive OBES test. A flag records whether the combination leads or is within five percentage points. This is a descriptive margin inherited from the earlier simulation design. No switching between the four marginal and two combination tests enters this comparison. The leader is chosen on noisy estimates, so the observed gap can overstate the true shortfall.

- paired_power.csv contains all 300 alternative cells. The columns include five size-corrected powers, seven paired power differences, the associated Monte Carlo standard errors and the rank correlation between LFM and the spatial L2 p-values under each alternative. A positive difference favors the first test in its label. The word four denotes the spatial combination of orders 2, 4, 6 and infinity. OB in a difference denotes the OBES combination of the original LFM and OBES infinity tests. The file dense_power.csv averages over full support (s = N) with one vote per cell. Heavy pools t3 and the normal mixture. Pooled combines AR and SAR. The paired bootstrap resamples the 2,000 null and 1,000 alternative panels separately, re-estimates the critical boundary and tie fraction in each resample, and uses the same panel indices for all five tests. It uses 1,000 replicates. The standard errors describe Monte Carlo precision for fixed designs. No inference across a population of designs is intended.

### Factor processes and error scatter

In factors.py, columns 1–3 use the coefficients and uniform loading ranges from Zhao, Ma and Feng (2026), Section 3, equations (7)–(8) of arXiv:2603.29764. The AR parameters are (−0.1, 0.2, −0.2). Variance targets are (20.25, 6.33, 5.98), lagged squared innovation coefficients are (0.31, 0.21, 0.10), and lagged variance coefficients are (0.61, 0.70, −0.31). The negative entry can produce a nonpositive variance. The variance update is floored at 1e−8 before taking a square root, retaining the signed coefficient. We initialize lagged innovations and factors at zero and variances at their targets, then discard 50 dates. The loading intervals are (0.3, 1.8), (−1, 1) and (−0.6, 0.9).

The five-factor design extends these three factors with two additional independent AR–GARCH processes. Their parameters were estimated on the July 1963 to June 2009 RMW and CMA series from the same release as the application. calibrate_factors.py computes the Gaussian quasi-likelihood estimates with variance targeting and a zero intercept in the AR equation. The simulation uses four-decimal coefficients frozen in factors.py and independent uniform (−1,1) loadings for the two extra factors. All loadings, factor innovations and error draws are generated independently. These choices for the extra two factors are specific to the current study.

Both designs have cross-sectional dependence. For AR the correlation at distance h is 0.4 to the power h. This refers to the asset index within a date. It induces no serial dependence. The SAR design adapts the row-normalized chain in equations (11) and (12) of the same JoE article at spatial coefficient 0.25. It uses a constant innovation variance before row normalization. Each design uses the same marginal scales. The two heavy-tailed distributions use a single scale draw for all N assets at each date, independently across dates and independently of the factors.

The OBES combination is calculated separately for every panel under both designs. Earlier exploratory comparisons motivated the two designs. These simulations describe performance conditional on the selected structures and do not establish a ranking under arbitrary dependence.

To recover the cutoffs used in Section 4.3, for AR use kappa(d) = (1+0.4^d)/(1-0.4^d). For SAR set v = sqrt(1 - psi^2) and u = psi/(1+v). On the infinite chain the inverse filter at lag h is u^|h| / v. Its normalized autocorrelation at lag h is (1+|h|v)u^|h|. This follows by summing the products of shifted geometric sequences. In the Neumann expansion a row at distance b from the boundary coincides with the infinite-chain row for the first b steps. Its remaining absolute error is bounded by 2 psi^(b+1)/(1-psi). Since the inverse filter also has geometric decay in lag, the endpoints contribute O(1/N) to each normalized sum of even powers. The limiting kappa_d is one plus twice the sum of the dth powers of the positive-lag autocorrelations. The script theory.py evaluates this sum.

The fixed energy levels in pilot_values.py are 2.7, 3.9, 3.3 at T = 80 and 2.7, 3.7, 3.2 at T = 120 for Gaussian, t3 and mixture errors, respectively. They were set by an independent pilot on the earlier design, with the same factor specification, before the change in cross-sectional correlation. This keeps the signals unchanged for comparisons with the earlier SAR results. The pilot targeted dense L2 power around one half. Neither the new AR powers nor the new OBES results enter the choice. The optional program pilot.py checks sensitivity by calculating approximate dense crossings for the current AR and SAR models from separate pilot draws. It holds the null fit and bootstrap critical value fixed, and does not alter the design constants. All primary tests refit the alternatives as specified in the paper.

### Implementation choices

- The six SM columns use a fixed unrestricted PQR pilot and refitted spatial medians in all 199 sign draws. L2inf and L246inf are joint rank tests. Their respective weights are (0.50, 0.50) and (0.40, 0.25, 0.25, 0.10), in ascending order of the norms. The published LS benchmark retains its original calibration.
- PY uses Pesaran and Yamagata's normal reference with p = .05 and delta = 1 in the residual correlation threshold. LS_L246inf uses Zhao, Ma and Feng's t moments, corrected variances, Gumbel component and standard Cauchy calibration. FLLM is the maximum squared unrestricted OLS t-ratio test of Feng, Lan, Liu and Ma. OB_Linf uses the published OBES equation (5), including the squared mean inverse distance, and equation (8).
- XZ5 and AT10 use the transformed top five and the adaptive scan over k = 1 through 10 of Xia and Zhang. The screen uses a unit constant. The graphical lasso penalty is 1.5 times the square root of log(N)/T. There are 199 Gaussian multiplier draws. A dual solver handles difficult graphical lasso fits under heavy tails.
- FLY and YYX use the normal power enhancement statistic of Fan, Liao and Yao and the Fisher rule of Yu, Yao and Xue. Both use an off-diagonal soft threshold starting at 2 times the square root of log(N)/T. The constant increases by 0.25 until Cholesky factorization succeeds. The common regularization is an implementation choice. For the YYX asymptotic marginal formulas see also X. Yu (2021), dissertation, Chapter 3. The optional moment correction in zhou.py is excluded from the tables and plots.
- LFM implements Liu, Feng and Ma's spatial-sign test, with 100 entrywise sign arrays for bootstrap centering, recomputed diagonal scales and a two-way split of the remaining dates for each ordered deletion pair.
- OB_L2inf denotes the OBES adaptive CC procedure of Zhao, Feng, Wang and Wang, Section 3. The inputs are the original paired LFM and OB_Linf p-values, before size correction. A component contributes half its cotangent below 0.5 and zero otherwise. The standard Cauchy survival probability gives the nominal p-value. An independent 5% calibration of this combined score is used for the power curves. The new spatial combination SM_L2inf instead uses the joint ranks from the refitted bootstrap. The procedure check_obes.py verifies the stored joint p-values against a direct evaluation of the original formula for all 348,000 panels.

## Regenerate all Monte Carlo scores from scratch

For speed on Linux or macOS, build the optional graphical lasso accelerator from the provided C++ source. Without the shared object, topk.py uses NumPy for the same updates. The full run is computationally intensive. Run in the replication directory with the same thread limits as above.

```sh
c++ -O3 -std=c++11 -fPIC -shared xz_glasso.cpp -o _xz_glasso.so
python check.py
python check_lsq.py
python check_signtest.py
python check_yyx.py
python verify_topk.py
python calibrate.py
python calibrate_factors.py
python crossed.py --workers 6
python check_factor.py
python report.py
python power.py
python grid_summary.py
python benchmark_gaps.py
python paired_power.py
python check_obes.py
```

The programs overwrite the corresponding outputs. Simulations checkpoint complete cells of 15 base test scores in runs/full/. The OBES combination is added from each pair of component scores when writing the 16-column main_scores.npz. With a complete set of cell files, python checkpoint.py rebuilds that archive without generating any new panel. Use a fresh directory for different designs or seeds. simulate.make_sample indexes the random streams by scenario and replication. The combined runner crossed.py computes all 16 tests on each panel, using separate random streams for the sign draws, Gaussian multipliers and LFM centering. The modular routines in simulate.py and compete.py also permit running one group of methods at a time. Last digits can differ across numerical libraries.

## Appendix A. Null rejection rates after wild bootstrap calibration

Table A.1 uses the restricted-residual wild bootstrap in Section 6, equation (35). With factors fixed, the same Rademacher sign multiplies all assets at a date and each benchmark is refitted to M S Z. Section 2.3, equations (11a) and (11b), gives the upper-tail counts. Table 2 and Table A.1 use the same 2,000 null panels per design (indices 0 through 1,999). The method rows and design columns have the same order in both tables for all ten benchmarks. Each regression and sign matrix is regenerated by the original cell and replication seed in simulate.make_sample. There are 48,000 independent panels and 199 common Rademacher sign vectors in each. We use the same benchmark_ranks function as in the empirical application. Original-calibration decisions are computed from all 2,000 rows per design of main_scores.npz. The six spatial median methods already use this calibration, so their decisions agree on every panel. No critical values, tie fractions or simulated alternatives from the size-corrected power comparison are used.

The following commands run in replication/ without C++ compilation or data downloads. The raw score caches are not needed.

~~~sh
python size_summary.py
python check_bootstrap_size.py
python size_table.py
cd ../diagnostics
pdflatex Bootstrap_size_v50.tex
~~~

Pages 2 and 3 of Bootstrap_size_v50.pdf pair the original frequencies from Table 2 with those from Table A.1 for every benchmark, first for (T,N) = (80,120) and then for (120,240). Page 1 reports the average, range and paired rejection counts. The absolute gap is the distance in percentage points from 5% in each design, averaged after taking absolute values. A binomial reference band uses the .025 and .975 quantiles for 2,000 trials with rejection probability .05. It is descriptive for a single design. Neither the band nor the pooled frequencies establish uniform size control. The application uses 1,999 or 9,999 signs for finer p-value resolution. The simulation uses 199 signs as in Table 2.

Size_comparison_v50.csv has paired rejection counts, percentages and differences for each of the 16 main methods and each of the 24 designs. The compressed archive common_null_decisions.npz uses the original simulation cell keys. The first ten columns store zero/one rejection decisions for PY, FLLM, the least-squares combination, XZ(5), AT(10), FLY, YYX, LFM, OB infinity and OB adaptive. The last column gives the number of rows evaluated for the ordered sums, including the observed row. The first six spatial median decisions come directly from the main simulation archive.

### Recompute from scratch

The reference route evaluates every statistic on all 200 rows and can be slow. In replication/, run the following commands on a machine with a C++ compiler. The optional fast kernels for graphical lasso, factor generation and quantiles have NumPy fallbacks.

~~~sh
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
g++ -O3 -std=c++11 -fPIC -shared -ffp-contract=off fast.cpp -o _fast.so
g++ -O3 -std=c++11 -fPIC -shared xz_glasso.cpp -o _xz_glasso.so
g++ -O3 -std=c++11 -fPIC -shared quantile.cpp -o _quantile.so
python bootstrap_size.py --part ls --stop 2000
python bootstrap_size.py --part sign --stop 2000
python bootstrap_size.py --part top --stop 2000
python size_summary.py --cache runs/boot --replications 2000
python check_bootstrap_size.py --reference runs/boot
python check_bootstrap_size.py
python size_table.py
~~~

For the faster route, use the same thread limits and compiler commands above. Then use the following commands in place of the three bootstrap_size.py commands. A clean cache is needed to force recalculation. Both routes use the same random signs and statistic definitions. Different floating-point solvers can yield small numerical differences.

~~~sh
g++ -O3 -march=native -fno-math-errno -std=c++11 -fPIC -shared fastols.cpp -o _fastols.so
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -fno-math-errno -ffp-contract=fast -fopenmp-simd -shared -fPIC fast_sign.cpp -o _fast_sign.so
g++ -O3 -march=native -ffp-contract=fast -fno-math-errno -std=c++11 -fPIC -shared xz_active.cpp -o _xz_active.so
g++ -O3 -mprefer-vector-width=512 -funroll-loops -march=native -ffp-contract=fast -fno-math-errno -std=c++11 -fPIC -shared xz_stop.cpp -o _xz_stop.so
g++ -O3 -mprefer-vector-width=512 -funroll-loops -march=native -ffp-contract=fast -fno-math-errno -std=c++11 -fPIC -shared xz_robust.cpp -o _xz_robust.so
python bootstrap_size.py --part ls --backend recorded
python bootstrap_size.py --part sign --backend recorded
python bootstrap_size.py --part top --backend recorded
~~~

The recorded route follows the kernel choices used in the experiment. For each 80-month design, the first 500 least-squares replications and first 75 sign-based replications used the reference functions. Other least-squares and sign-based runs used batched numerical routines. The file top_full_or_initial.txt identifies ordered-sum batches evaluated before the positive-definite initialization update. In that list T=80 used xz_active on all rows and T=120 used xz_stop. The other batches used xz_robust with a positive-definite starting matrix. These solvers re-estimate the precision matrix for every evaluated row with the original penalty. The original implementation is the fallback for unconverged rows. The reference check re-evaluates the observed row and 199 signed rows of panels 1, 501 and 2,000 in every design and compares all ten rejection decisions.

For the two ordered-sum tests only, computation can stop after a nonrejection becomes mathematically certain. For every partial sum k=1,...,10, at least ten signed rows must already exceed its observed value by a strict positive tolerance. This implies that XZ(5) has rank at least 11. The column attaining the eventual maximum standardized observed sum in AT(10) must also have ten larger values. Centering and dividing by any common positive column scale preserve that ordering. Each of the ten signed row maxima is then larger than the observed maximum. Thus the 5% decisions equal those from the full set of 199 sign draws. Such rows store decisions only. Every possible rejection and every portfolio p-value uses all draws. Uncomputed tails are never treated as numerical p-values.

## Empirical application

[Data links and file descriptions](replication/DATA_SOURCES.md) give both direct CSV downloads and the original Kenneth R. French Data Library links. In replication/, run `python prepare_panel.py` to rebuild [the full-sample panel](replication/data/Alpha_monthly_panel_200907_202406.csv) from the included sources. The 100 dependent variables in this file already have RF subtracted.

Table 4 compares all 18 methods within each column and highlights all ties for the largest number of rejections. The rank_main fields in the archived summaries describe the original 16 primary procedures and are not used for highlighting.

Tables 3 and 4 use a common restricted-residual wild bootstrap for all tests. Appendix A evaluates this rule on simulated null panels. Table 2 retains the individual methods' calibrations. The power figures retain method-specific size correction from simulated null panels. Neither the simulation quantiles nor the analytical benchmark reference laws enter Tables 3 and 4.

### Reproduce the empirical tables from the saved ranks

Run the following commands in replication/ after installing requirements.txt. No return data or compiled code are needed for this part.

~~~sh
python empirical.py
python check_empirical.py
python compare_windows.py
python tail_diagnostic.py
python plot_monthly.py
python empirical_table.py
cd ../diagnostics
pdflatex Empirical_results_v50.tex
~~~

The file window_ranks.csv stores the 18 integer ranks of the observed row in each of 1,054 fits. The metadata columns T, start, end, p and B denote the number of months, first and last month (YYYYMM), number of factors and number of draws. Divide each rank R by B+1 to recover window_pvalues.csv. The four reported decimals are exact on both rank grids. The 5% decision uses 20 R <= B+1, before any rounding.

The file empirical.csv extracts the full sample and three disjoint five-year windows under both specifications. Empirical_pvalues_v50.csv places the 18 methods in rows. The two columns of Table 3 give full-sample p-values under FF3 and FF5. The additional five-year fits remain available in empirical.csv. Rolling_rejections_v50.csv gives the number of windows, integer count of rejections, percentage and rank among the 16 main tests for each method, window length and model. Equal counts have equal ranks. The final two methods are auxiliary and have no rank. The chart in diagnostics/Empirical_results_v50.pdf uses all four primary window lengths.

The six proposed tests are L2, L4, L6, Linf and the Cauchy combinations of L2 and Linf and of all four tests. The weights of the last two are (0.50, 0.50) and (0.40, 0.25, 0.25, 0.10). The next ten rows are PY, FLLM, the Cauchy combination of four least-squares tests, XZ(5), AT(10), FLY, YYX, LFM, OB infinity and OB adaptive. SM_L2inf_80_20 and CM_Linf are the combination of L2 and Linf with weights (0.80, 0.20) and the Linf test based on a common spatial median.

### Recompute from the monthly data

Run from replication/. The C++ routines speed up the repeated precision matrix and pairwise scale calculations. The sign draws for a fit are deterministic and do not depend on the worker count. In a fresh directory use the following commands.

~~~sh
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
g++ -O3 -std=c++11 -fPIC -shared xz_glasso.cpp -o _xz_glasso.so
g++ -O3 -std=c++11 -fPIC -shared quantile.cpp -o _quantile.so
python common_scores.py --data data --workers 9 --cache runs/common
python empirical.py --cache runs/common
python check_empirical.py --repeat --data data
python tail_diagnostic.py --data data
python plot_monthly.py
python compare_windows.py
python empirical_table.py
python empirical_details.py data
python exposures.py data
~~~

The optional command python check_empirical.py --cache runs/common independently reconstructs the ranks of all 18 procedures from all 1,054 raw matrices. The program empirical_details.py checks FLY's normal-reference decisions for the fixed windows and records the original log probabilities and recalibrated p-values in FLY_calibration.csv. It also regenerates rolling_combinations.csv for paired decisions, p-values close to the cutoff and the timing of XZ(5) rejections.

For a local copy of the two CSV input files, replace data in these commands with that directory. Otherwise the scripts download and verify the archived files. DATA_SOURCES.md describes their origin and SHA-256 verification. The two verified CSV inputs and the prepared panel are in replication/data. The intermediate sign-draw arrays are excluded. A partial run resumes automatically from completed .npy files. Use a fresh cache directory after changes to the code or the draws.

The full sample covers July 2009 through June 2024. The disjoint five-year periods in empirical.csv begin in July 2009, July 2014 and July 2019. Each fit uses the same 100 portfolios. We retain 60 and 120 months as reference lengths in the replication files. The four main lengths of 80, 90, 100 and 110 months yield 101, 91, 81 and 71 monthly windows per model, respectively. All 688 fits in this comparison use 1,999 sign draws. Decisions use the observed rank and all bootstrap ranks with a 5% cutoff. Frequent overlap makes the comparisons descriptive.

The residual kurtosis diagnostic uses 99,999 Gaussian draws conditional on each observed design. With no data argument, tail_diagnostic.py redraws the diagnostic from the saved values. The eight monthly plots use the first month after each window as its evaluation month. The underlying window includes its start and end months. The last evaluation date is July 2024 and the last return is for June 2024.

### Four window lengths

Run python compare_windows.py in replication/ to generate the following files. The comparison checks the decisions against both the integer ranks and the archived six-length frequencies. Each method is evaluated on every eligible window for both models.

- Window_comparison_v50.csv has one row per method and calendar. The first four percentage columns contain FF3 results for 80, 90, 100 and 110 months. The next four contain FF5 results in the same order, as in Table 4. Rejection counts follow in matching order. All uses every window for its length. Matched keeps just the 71 common ending months from August 2018 through June 2024. For example, 80_F3_pct gives the rejection percentage for an 80-month window under three factors. The count appears in 80_F3_rejections. Percentages are on a 0 to 100 scale.
- Rolling_pvalues_v50.csv reports the 688 fits in the four-length comparison. The column common_end flags end dates that are available at all four lengths. A value of one selects the matched calendar. The same p-values enter both summaries.
- comparison_long.csv gives complete counts, percentages and ranks in long format, for all and matched dates. Both sets of ranks compare the first 16 tests and allow ties.
- paired_windows.csv compares the combination of all four spatial median tests with every method on the same windows. A positive difference is a higher rejection percentage for the combination of all four tests.

The archived 60- and 120-month fits cover 121 and 61 ending dates per model. The three fixed 60-month fits per model are reused once each. Neither the 180-month fits nor the two reference lengths enter the four-length comparison. The reference lengths were examined before the intermediate windows were chosen. The common-ending-month check fixes the end dates while allowing each starting date to depend on the window length.

### Common bootstrap

In each fit, hold the observed factors fixed, fit the no-intercept regression under the null and apply a single independent Rademacher sign per date to the full residual vector. The spatial median tests follow equations (10) and (11) of the paper, retaining the original pairwise scales. Each benchmark uses the same signs. Regressing the signed restricted residuals on the factors again is equivalent for these statistics to adding the restricted fitted part back first. Re-estimate the intercept and all regression-based nuisance inputs on each draw.

Each data matrix has the observation in row zero and B signed rows. For XZ(5) and AT(10), recompute the precision estimate on each row. AT(10) standardizes each of ten ordered partial sums by its bootstrap mean and standard deviation, then takes the largest standardized sum. The sign draws replace the separate Gaussian multiplier law. For LFM, subtract the mean of the signed quadratic scores from every row and use its own estimated split-sample trace in the denominator. This replaces the separate bias simulation. FLY uses its Wald and screening components together. PY, the individual least-squares norm statistics, the YYX Wald component and the OB infinity statistic retain their original score transformations.

Compute each upper-tail p-value by adding one to the number of other rows with a statistic at least as large and dividing by B+1. Resolve ties with independent uniform labels for each column and each combined score. For the combination, subtract 1/[2(B+1)] from each component p-value before applying the weighted Cauchy, Fisher or truncated Cauchy rule, then repeat the upper-tail count for the combined score. The code implements these counts by sorting. The least-squares combination averages four cotangents. YYX combines the Wald and FLLM components by Fisher's rule. The OB adaptive test uses the positive cotangent terms for LFM and OB infinity, each with weight one half. This is a common bootstrap comparison of the statistics. It does not establish equal finite-sample size or provide a validity theorem for every benchmark.

The full sample and fixed periods use B = 9,999 and seed [318201, period, p], with period equal to 0 for the full sample and 1, 2, 3 for the successive fixed periods. The remaining windows use B = 1,999 and seed [318201, 10, T, u, p] with zero-based starting month u. Each fit uses the same sign matrix for all tests. Spatial ties use the generator after drawing signs. The auxiliary fits use a copy of that state. Benchmark ties use [834533, T, u, p]. See common_scores.py for raw scores and empirical.py for the rank transformations.

## Test a new panel

Supply a complete T by N matrix Y of excess returns and the uncentered factor matrix F without a constant. For an intercept-only model, F has zero columns.

```python
import numpy as np
from alpha import Panel, refit_test, names
rng = np.random.default_rng(1809)
panel = Panel(Y, F)
signs = rng.choice([-1., 1.], size=(9999, Y.shape[0]))
p = refit_test(panel, signs, rng)
print(dict(zip(names, p)))
```

The model assumes elliptical errors independent of the entire factor sequence, with conditionally independent directions given the radii. The size-correction routines are for simulated alternatives only.

## Paired power diagnostic

The stand-alone table in diagnostics/Power_Contrasts_v50.pdf puts both quadratic procedures and the two adaptive competitors alongside the combination of all four tests. Its upper panel uses s = N. The two differences compare LFM with spatial L2 and the combination of all four tests with the adaptive OBES procedure. Its lower panel averages eight settings separately for each sample size and support. All entries are calculated from the same archive as Figures 1–4. To regenerate the table after paired_power.py, run these commands in replication/.

```sh
python contrast_table.py
cd ../diagnostics
pdflatex Power_Contrasts_v50.tex
```
