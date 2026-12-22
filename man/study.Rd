\name{simulate_study}
\alias{simulation_grid}
\alias{simulate_study}
\title{Simulation designs and size-corrected power at a single design}
\description{Inspect the design grid or draw fresh panels using R.}
\usage{
simulation_grid()

simulate_study(T = 80L, N = 120L, p = 3L, law = "N", dep = "AR",
               support = unique(c(1L, min(6L,N), min(24L,N), N)),
               energy = NULL,
               null_reps = 100L, reps = 50L, B = 199L, seed = 1L,
               methods = c("SM", "all"))
}
\arguments{
  \item{T,N,p}{Numbers of dates, assets and factors as in \code{\link{simulate_panel}}.}
  \item{law}{Error law, one of \code{"N"}, \code{"t3"} and \code{"Mix"}.}
  \item{dep}{One of \code{"AR"} and \code{"SAR"}.}
  \item{support}{Distinct signal counts between 1 and N.}
  \item{energy}{Signal parameter passed to \code{\link{simulate_panel}}.
  At lengths 80 and 120 the default uses the paper's settings.}
  \item{null_reps,reps}{Number of null panels (at least two) and number
  of alternatives per support size (at least one).}
  \item{B}{Number of bootstrap draws per panel.}
  \item{seed}{Nonnegative integer seed, or \code{NULL} for the current stream.}
  \item{methods}{Use \code{"SM"} for the six proposed tests or
  \code{"all"} to include the ten benchmarks with their own calibrations.}
}
\details{
For each method the empirical cutoff and probability of rejection at ties
yield five percent on the null training panels. Each tie contributes
this probability to power. Size uses unadjusted p-values at most 0.05.
}
\value{
\code{simulation_grid} returns 324 rows with zero-based cell identifiers,
design parameters, support size and replication counts.
\code{simulate_study} returns the original \code{size} proportions,
\code{critical} cutoffs and tie probabilities, a matrix of \code{power}
proportions by support and method, the raw \code{null} and
\code{alternatives} p-values and scores, and the \code{design}.
}
\examples{
head(simulation_grid())
trial <- simulate_study(T = 40, N = 16, support = c(1, 8), energy = 2,
                        null_reps = 5, reps = 2, B = 9)
trial$power
}
\seealso{\code{\link{refit_simulation}}, \code{\link{simulation_results}}}
