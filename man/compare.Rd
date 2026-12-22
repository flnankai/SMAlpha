\name{alpha_compare}
\alias{alpha_compare}
\title{Compare spatial median tests with ten benchmark tests}
\description{Compute joint alpha tests using either the common wild bootstrap
or the original benchmark calibrations.}
\usage{
alpha_compare(Y, F = NULL, B = 199L, seed = 1L,
              calibration = c("common", "original"), signs = NULL)
}
\arguments{
  \item{Y}{Numeric matrix of excess returns, one row per date and one column per asset.}
  \item{F}{Uncentered factor matrix with the same dates and no intercept.
  Use \code{NULL} for a location problem.}
  \item{B}{Number of draws, at least two. If \code{signs} is supplied and
  \code{B} omitted, its row count is used.}
  \item{seed}{A nonnegative integer for a reproducible call preserving
  the caller's RNG state, or \code{NULL} to advance the current stream.}
  \item{calibration}{Use \code{"common"} for portfolio data and appendix
  size comparisons, or \code{"original"} for Table 2.}
  \item{signs}{Optional matrix of Rademacher draws with B rows and
  one column per date. The original top-k and sign bias calibrations
  draw independent Gaussian multipliers and entrywise signs, respectively.}
}
\details{
The first six results correspond to four marginal spatial median tests
and the two- and four-component Cauchy combinations. The benchmarks are
PY, FLLM, LS_L246inf, XZ5, AT10, FLY, YYX, LFM, OB_Linf and OB_L2inf.
The last two controls use weights 0.80 and 0.20 on the endpoint norms or
a common spatial median. With the common calibration, each sign is shared
by all assets at one date. XZ5 and AT10 refit the precision estimate on
every draw. The full comparison requires at least ten assets, residual
degrees of freedom above twelve, more observations than factors in each
half, and squared norm of the residualized constant greater than one.
Singular fits, zero scales and numerical failures raise errors.
}
\value{
A list with the named vector \code{p.value}, the corresponding
\code{calibration.score} for size-corrected power (smaller is stronger),
\code{calibration}, \code{B}, \code{seed}, and the fitted \code{proposed}
and \code{common.median} tests. With original calibration, the score is
the negative statistic for FLY and the log product of two component
probabilities for YYX. Use \code{p.value} for inference.
}
\examples{
x <- simulate_panel(T = 40, N = 15, seed = 2026)
alpha_compare(x$Y, x$F, B = 19)$p.value
}
\seealso{\code{\link{rolling_alpha}}, \code{\link{simulate_study}}}
