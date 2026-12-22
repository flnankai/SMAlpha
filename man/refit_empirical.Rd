\name{refit_empirical}
\alias{refit_empirical}
\title{Refit the full and rolling portfolio panels from the monthly data}
\description{
Fit the three- and five-factor models using fresh random signs and simulate
the distribution of residual kurtosis conditional on each factor design.
The function rebuilds the statistics for Tables 3 and 4 and Figures 5 and 6
from the two monthly return and factor files.
}
\usage{
refit_empirical(B_full = 9999L, B_window = 1999L, seed = 1L,
                method = c("all", "SM"), windows = c(80, 90, 100, 110),
                out_dir = NULL, B_tail = 99999L, by = 1L,
                batch_size = 2000L, verbose = FALSE)
}
\arguments{
  \item{B_full}{Number of sign draws in each full-sample fit, at least two.}
  \item{B_window}{Number of sign draws per rolling fit, at least two.}
  \item{seed}{Nonnegative integer seed for the first full-sample fit.}
  \item{method}{Use \code{"all"} for all 18 rows of the empirical tables or
    \code{"SM"} for the six proposed tests.}
  \item{windows}{Distinct integer window lengths in months, from 19 to 180.}
  \item{out_dir}{Optional output directory for \file{Table3.csv},
    \file{Table4.csv}, \file{monthly_pvalues.csv}, \file{tail_diagnostic.csv}
    and \file{Figure5.pdf}. The function also writes \file{Figure6.pdf}
    when \code{windows} includes 80 and \code{by = 1}. Files with the
    indicated names are replaced.}
  \item{B_tail}{Number of Gaussian draws for each residual diagnostic.}
  \item{by}{Positive integer step between successive window starts.}
  \item{batch_size}{Maximum number of simulated Gaussian columns per batch.}
  \item{verbose}{If true, report progress by model and window length.}
}
\details{
The panel comes from \code{\link{alpha_data}}. With \code{method = "all"},
\code{\link{alpha_compare}} uses the common sign calibration. The original
design and sign draws are shared across tests within each fit. With
\code{method = "SM"}, the function calls \code{\link{alpha_test}} for
the full sample and \code{\link{rolling_alpha}} for each window length.
A window starts in July 2009 and advances by \code{by} months until the
end of the panel. Its evaluation month follows its last observation.

For each factor design the function regresses the portfolio returns and
the simulated standard Gaussian vectors on a constant and the factors.
The kurtosis of a residual vector \eqn{e} is
\eqn{T\sum_t e_t^4/(\sum_t e_t^2)^2}. Each tail probability equals one plus
the number of simulated kurtoses at least as large as the observed value,
divided by \code{B_tail + 1}. The two models share the Gaussian draws.

Seeds advance by one for each full-sample fit (FF3 then FF5), each rolling
fit (model, window length, start month) and the final Gaussian simulation.
Seeds wrap around at \eqn{2^{31}}. The default run re-estimates all
benchmarks in each draw and can take substantial time. Fresh Monte Carlo
results may differ from the archived tables. See
\code{\link{empirical_results}} to reproduce the original draws' summaries.
}
\value{
A list containing full-sample probabilities (\code{table3}), rolling
rejection percentages at the five percent level (\code{table4}), rejection
counts (\code{rejections}), window counts (\code{windows}), and a logical
matrix indicating all column maxima (\code{best}). The \code{monthly} data
frame contains dates, window specifications, seeds and all rolling
probabilities. The \code{figure6} data frame gives the six FF5 probability
paths for 80-month windows and has zero rows when that length is omitted.
The \code{tail} data frame contains observed residual kurtoses, upper-tail
counts including the observation, and probabilities for each portfolio.
The \code{figure5} data frame gives the corresponding histogram counts.
The list also records output paths in \code{files} and the settings
\code{method}, \code{seed}, \code{B_full}, \code{B_window}, \code{B_tail}
and \code{by}.
}
\examples{
# Short demonstration with one rolling fit for each factor specification.
z <- refit_empirical(B_full = 19L, B_window = 19L, method = "SM",
                     windows = 80L, by = 101L, B_tail = 99L)
z$table3
z$figure6
}
