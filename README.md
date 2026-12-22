# SMAlpha 1.0.0

**Higher-Order Spatial Median Tests for Alpha in High-Dimensional Factor Models**  
Ping Zhao and Long Feng · manuscript v50

## Installation

SMAlpha requires R 4.1 or later and uses only standard R packages. To install the [1.0.0 source package](https://github.com/flnankai/SMAlpha/releases/download/v1.0.0/SMAlpha_1.0.0.tar.gz) directly from R, run

~~~r
install.packages(
  "https://github.com/flnankai/SMAlpha/releases/download/v1.0.0/SMAlpha_1.0.0.tar.gz",
  repos = NULL, type = "source"
)
~~~

To install from GitHub with the `remotes` package, run

~~~r
remotes::install_github("flnankai/SMAlpha")
~~~

[Reference manual (PDF)](https://github.com/flnankai/SMAlpha/releases/download/v1.0.0/SMAlpha_Reference.pdf) · [Replication bundle (ZIP)](https://github.com/flnankai/SMAlpha/releases/download/v1.0.0/SMAlpha_1.0.0.zip) · [Replication guide](inst/REPLICATION.md) · [Data sources](inst/replication/DATA_SOURCES.md)

## Reproduce the paper

After installation, run the following commands in a working directory of your choice.

~~~r
library(SMAlpha)
r <- reproduce_paper("results")
stopifnot(all(r$checks))
r$empirical$table3
r$empirical$table4
~~~

Use a dedicated output directory. Named outputs in that directory will be replaced. The computation reads 348,000 panel scores, paired decisions on 48,000 null panels and 1,054 sets of empirical ranks. It rebuilds the monthly portfolio panel from two archived CSV files. Figure 5 uses refitted residual kurtoses and archived Gaussian tail probabilities. The figures use R graphics. Small typographic differences from the manuscript PDFs are expected.

| Outputs | Computation |
| --- | --- |
| Table1.csv, ARE.csv, Cutoffs.csv | Factor settings, efficiency and signal cutoffs |
| Table2.csv, TableA1.csv, Size_comparison.csv | Original and common-bootstrap size in percent |
| Figures 1 to 4, power_corrected.csv | Size-corrected power by model, sample size, distribution, dependence and number of nonzero alphas |
| size.csv, critical.csv | Proportions, cutoffs and fractional rejection weights at ties |
| Table3.csv, Table4.csv, Rolling_counts.csv | Full-sample probabilities, rolling percentages and counts |
| Figures 5 and 6, Figure5_data.csv, Figure6_data.csv | Residual diagnostic and monthly probability paths |
| Empirical_all_fits.csv, Validation.csv | All portfolio results, including additional windows, and validation flags |

## Fit a new panel

Rows are dates. Columns of Y contain excess returns and columns of F contain the corresponding uncentered factors. Supply complete numeric data with the same dates and omit the intercept column. For a location problem use F = NULL. The output of alpha_test contains the estimated alpha vector, self-normalized scores, observed statistics, bootstrap draws and p-values.

~~~r
library(SMAlpha)
d <- alpha_data()
Y <- d$Y
F <- d$F
fit <- alpha_test(Y, F, B = 1999L, seed = 2026L)
fit$p.value
head(fit$alpha)
comparison <- alpha_compare(Y[1:80, ], F[1:80, ], B = 39L)
comparison$p.value
w <- rolling_alpha(Y, F[,1:3], window = c(80L,90L,100L,110L),
                   dates = d$dates, B = 199L, by = 1L)
w$rejection.rate
~~~

The four weights in order 2, 4, 6 and infinity are 0.40, 0.25, 0.25 and 0.10. The two-component test weights both endpoints equally. Use alpha_compare with common calibration for empirical comparisons and original calibration for the simulation size benchmarks. The first six entries give the proposed tests, the next ten give the benchmarks and the final two give the alternative endpoint weights and the common-median control. Each method can be selected by name, for example comparison$p.value["LFM"]. See help("SMAlpha") and help("alpha_compare").

## Explore and rerun the experiments

~~~r
head(simulation_grid())
z <- simulation_draws(168L)
colMeans(z$common.reject)
small <- refit_simulation("pilot", cells = 180L, null_reps = 3L,
                          reps = 2L, B = 9L, seed = 2026L)
small$grid
small$power
~~~

The small run only exercises the pipeline. For new full-scale R calculations use the following commands in separate output directories. They are computationally demanding, particularly the repeated precision estimates. Simulation checkpoints allow the same call to resume or extend a run.

~~~r
sim <- refit_simulation("simulation-R", verbose = TRUE)
emp <- refit_empirical(out_dir = "empirical-R", verbose = TRUE)
~~~

Native R runs use R's random-number generator and therefore have fresh Monte Carlo variation. To check original sign draws directly in R, run the installed verification script. It refits six tests on each full-sample model and all 18 procedures in the first 80-month FF5 window.

~~~r
source(system.file("scripts", "verify_refits.R", package = "SMAlpha"))
~~~

## Original random streams

The optional reference programs require Python 3.12 and the versions recorded in requirements.txt. Use a dedicated Python environment. Run this R block with the absolute name of the environment's interpreter or use a Python executable on PATH.

~~~r
py <- Sys.getenv("SMALPHA_PYTHON", "python3")
req <- file.path(replication_files(), "requirements.txt")
system2(py, c("-m", "pip", "install", "-r", shQuote(req)))
work <- rerun_study("original-run", task = "check", python = py)
~~~

To regenerate the study at its original scale, replace the task with "all" and set workers to the desired process count. Individual tasks "simulation", "appendix" and "empirical" are available. Resume only a trusted working directory with the same settings. Use the returned replication folder as source_dir in reproduce_paper to summarize it. The optional programs use the original seeds. Numerical libraries and tie handling can affect individual fits.

The installed REPLICATION.md documents the reference implementation and additional diagnostics. Typesetting scripts that compare LaTeX tables to the manuscript use the separate v50 manuscript archive. For data provenance and download links see replication/DATA_SOURCES.md. The installed replication directory is located by replication_files(). The original data retain their own terms.
