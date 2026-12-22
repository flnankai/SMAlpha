\name{SMAlpha-package}
\alias{SMAlpha-package}
\alias{SMAlpha}
\docType{package}
\title{Spatial median tests for high-dimensional factor pricing models}
\description{
Companion package to \emph{Higher-Order Spatial Median Tests for Alpha in
High-Dimensional Factor Models} by Ping Zhao and Long Feng.
}
\details{
Use \code{\link{alpha_test}} to test a new panel and \code{\link{alpha_compare}}
for all methods. See \code{\link{rolling_alpha}} for moving windows and
\code{\link{alpha_data}} for the monthly panel.

Run \code{\link{reproduce_paper}} to reproduce all tables and figures from
the archived results. \code{\link{simulation_draws}} retrieves individual
panel scores. For fresh simulations or fresh estimates from the returns,
see \code{\link{refit_simulation}} and \code{\link{refit_empirical}}.
\code{\link{theory_results}} returns the numerical efficiency and power
calculations. \code{\link{rerun_study}} launches the original programs.
}
\examples{
d <- alpha_data()
alpha_test(d$Y, d$F, B = 19L, seed = 2026L)$p.value
}
