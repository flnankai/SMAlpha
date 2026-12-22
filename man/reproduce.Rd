\name{reproduce_paper}
\alias{reproduce_paper}
\alias{replication_files}
\alias{rerun_study}
\title{Reproduce the paper or launch the reference calculations}
\description{
Recompute all tables and figures from archived scores and empirical ranks
using R. The optional reference engine runs the original Python programs
in a separate working directory.
}
\usage{
reproduce_paper(out_dir = "SMAlpha-results", source_dir = NULL)

replication_files()

rerun_study(out_dir,
            task = c("check", "simulation", "appendix", "empirical", "all"),
            workers = 1L, python = Sys.getenv("SMALPHA_PYTHON", "python3"))
}
\arguments{
  \item{out_dir}{For \code{reproduce_paper}, a directory for tables, figures
  and validation results. Files with the same output names are replaced.
  For \code{rerun_study}, use a new folder or a trusted working copy
  created by the same version. The scripts are executed in this directory.}
  \item{source_dir}{Optional directory with the same layout as the installed
  replication files. Defaults to the installed archive.}
  \item{task}{The default runs independent numerical checks. Other choices
  regenerate the main simulation, the bootstrap size comparison, the
  empirical results or all three, respectively.}
  \item{workers}{Positive integer number of worker processes.}
  \item{python}{Python executable. The reference environment uses Python
  3.12 with the packages in \file{replication/requirements.txt}.}
}
\details{
\code{reproduce_paper} rebuilds Tables 1 to 4 and A.1 and Figures 1 to 6.
It writes efficiency and cutoff calculations, plot data, counts and
\file{Validation.csv}. R redraws the figures with its own graphics
engine. The panel scores, signed ranks and Gaussian diagnostic
probabilities retain the original random draws.

\code{rerun_study} copies the replication tree into a fresh working
directory and keeps completed intermediate files for resumption.
Use a separate directory for a changed protocol. Full runs
are computationally expensive. The \code{"all"} option writes R output
in the \file{results} subdirectory. Individual tasks may use the archived
inputs for the remaining tasks. See \file{REPLICATION.md} for diagnostics.
Use \code{\link{refit_simulation}} and \code{\link{refit_empirical}} for
fresh draws in R.
}
\value{
\code{reproduce_paper} invisibly returns \code{parameters}, \code{theory},
\code{simulation}, \code{empirical} and a named logical vector \code{checks}.
A failed cross-check raises an error. \code{replication_files} returns
the installed input directory. \code{rerun_study} invisibly returns the
replication directory in the working copy.
}
\examples{
file.exists(file.path(replication_files(), "main_scores.npz"))
\dontrun{
a <- reproduce_paper("results")
a$empirical$table4
rerun_study("reference-run", task = "check")
}
}
