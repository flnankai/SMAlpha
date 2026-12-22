\name{refit_simulation}
\alias{refit_simulation}
\title{Refit the simulation experiment in R with per-cell checkpoints}
\usage{
refit_simulation(out_dir, cells = NULL, null_reps = 2000L, reps = 1000L,
                 B = 199L, seed = 1L, methods = c("all", "SM"),
                 chunk_size = 10L, verbose = interactive())
}
\arguments{
  \item{out_dir}{Writable directory for checkpoints, summaries and plots.
    Create a separate directory for each seed, sign count or method set.}
  \item{cells}{Integer cell identifiers from 0 to 323 as listed by
    \code{\link{simulation_grid}}. Matching null cells are included
    automatically. The default selects the full experiment.}
  \item{null_reps, reps}{Requested numbers of independent panels in each
    null and alternative design, respectively.}
  \item{B}{Number of bootstrap draws. Use at least two for the full comparison.}
  \item{seed}{Nonnegative integer for deterministic cell and replication
    seeds. The caller's random number state is preserved.}
  \item{methods}{Use \code{"all"} for the sixteen tests of Table 2 or
    \code{"SM"} for the six proposed tests.}
  \item{chunk_size}{Save a complete checkpoint after each block of at most
    this many replications.}
  \item{verbose}{Logical. Report progress for each cell and block.}
}
\description{
Generate new panels with \code{\link{simulate_panel}}, fit the tests and
compute empirical size, restricted-residual bootstrap size and
size-corrected power. The full experiment is computationally intensive.
Use \code{\link{simulation_results}} for the published numerical results
from the archived replications.
}
\details{
The full comparison uses \code{\link{alpha_compare}} for original test
calibrations in all cells and common sign calibration in null cells.
Both calibrations use the same panels and sign draws. With
\code{methods = "SM"}, \code{\link{alpha_test}} provides all six
p-values and both size calculations coincide. Separate lower-tail
cutoffs and fractional tie weights match empirical size to 5 percent
within each null design. The FLY and YYX cutoffs use monotone scores
to retain numerical precision in the tails.

Each file in the \file{checkpoints} directory records the cell,
random number generator settings, seed, method set, sign count
and completed replicate values. Restart with the same arguments
to reuse the completed blocks. Increasing the requested replication
counts appends the missing replicates. Decreasing them analyzes the
requested prefix while retaining the longer checkpoint. Summaries
apply to the current selection. Use a single writer per directory.

The random streams belong to R. Results from new simulations vary
from the archived experiment. The defaults generate 48,000 null panels
and 300,000 alternative panels. Small counts are useful for testing
the workflow.
}
\value{
A list of data frames \code{grid}, \code{size}, \code{common},
\code{critical}, \code{comparison} and \code{power}, plus vectors
\code{files} and \code{checkpoints} of output paths. The size and power
frames report probabilities. The comparison frame gives paired counts
and percentages. For all 24 null designs, \code{table2} reports percentages
in manuscript order and \code{tableA1} is included with \code{methods =
"all"}. Figures are drawn for each complete sample-size block, with
benchmark plots for the full comparison. Summary filenames start with
\file{refit_}.
}
\examples{
out <- tempfile("refit-")
run <- refit_simulation(out, cells = 180L, null_reps = 2L, reps = 1L,
                        B = 3L, methods = "SM", verbose = FALSE)
run$grid
run$power
unlink(out, recursive = TRUE)
}
