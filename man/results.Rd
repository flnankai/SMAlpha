\name{simulation_results}
\alias{simulation_results}
\title{Recalculate simulation sizes and size-corrected power}
\usage{
simulation_results(out_dir = NULL, source_dir = NULL)
}
\arguments{
  \item{out_dir}{Optional directory for six CSV files and Figures 1 to 4
    as vector PDFs. A missing directory is created. Existing output files
    of the same names are overwritten. With \code{NULL}, no files are written.}
  \item{source_dir}{Directory containing \file{main_scores.npz} and
    \file{common_null_decisions.npz}. The default uses the installed
    replication archives. Custom archives must have the same experimental
    design, ordered columns, cell keys, types and dimensions.}
}
\description{
Rebuild Tables 2 and A.1 and the data underlying Figures 1 to 4 from
replicate-level scores and bootstrap rejection indicators using base R.
The computation uses the saved replications and requires no Python runtime.
}
\details{
For each of 24 null designs, Table 2 uses the original calibrations
at a 5 percent nominal level. Table A.1 uses the restricted-residual
wild bootstrap decisions for the ten benchmark tests on the same
2,000 samples. The paired counts report where those decisions differ.

Each method has its own null cutoff in each design. The cutoff is
the 100th smallest of 2,000 scores. The fraction of ties counted as
rejections is chosen so that exactly 100 rejections are spent in
the null sample. The identical cutoff and tie fraction are applied
to 1,000 independent alternative replications at each support size.
All 300 alternative designs enter the graphs.

The archives use NumPy version 1 matrix headers in C order. Scores
are little-endian doubles. Common bootstrap decisions are unsigned
bytes, with a final column recording the number of rows used for
the ordered tests. The first block contains the 120-month designs
and the second the 80-month designs.
}
\value{
A named list with the following elements.
\item{table2, tableA1}{Rejection percentages in manuscript order.
  Each row identifies a panel, sample length, number of assets and method.
  Scenario columns encode the number of factors, dependence model and
  error law. For example, \code{p3_AR_N} denotes three factors, AR
  dependence and Gaussian errors.}
\item{power}{Size-corrected rejection probabilities by method and design.
  \code{s} counts nonzero intercepts and \code{energy} gives the signal
  multiplier.}
\item{critical}{Per-design score boundaries, tie probabilities and counts.}
\item{size}{Rejection probabilities under the original null calibrations.}
\item{comparison}{Paired null rejection counts and percentages, including
  the difference in percentage points.}
\item{files}{Paths to the six CSV files and four plots, or an empty
  character vector when no output directory was given.}
}
\examples{
ans <- simulation_results()
ans$table2[1:6, c("method", "p3_AR_N", "p3_AR_t3", "p3_AR_Mix")]
}
