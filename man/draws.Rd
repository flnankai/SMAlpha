\name{simulation_draws}
\alias{simulation_draws}
\title{Retrieve paired replicate-level results for one simulation cell}
\description{Read one cell from the archived simulation and restore
the original p-values for all sixteen procedures in Table 2 order.}
\usage{
simulation_draws(cell, source_dir = NULL)
}
\arguments{
  \item{cell}{One zero-based identifier from \code{\link{simulation_grid}}.}
  \item{source_dir}{Optional directory containing the two score archives,
  as in \code{\link{simulation_results}}.}
}
\value{
A list with the \code{design} row, original \code{p.value} matrix,
\code{calibration.score} matrix for size-corrected comparisons and
\code{common.reject} matrix of logical rejection decisions at five
percent. The last entry is available for null cells and is \code{NULL}
under alternatives. Rows pair all tests on the same panel.
}
\examples{
a <- simulation_draws(0)
cbind(original = colMeans(a$p.value <= .05), common = colMeans(a$common.reject))
}
