\name{empirical_results}
\alias{empirical_results}
\alias{alpha_data}
\alias{rolling_alpha}
\title{Monthly portfolio data, rolling alpha tests and empirical results}
\description{
Reconstruct the monthly portfolio panel, fit rolling spatial median tests
to a return matrix or recover Tables 3 and 4 and Figures 5 and 6 from
the archived empirical calculations.
}
\usage{
alpha_data(data_dir = NULL, panel_path = NULL)

rolling_alpha(Y, F = NULL, window = 80L, dates = NULL, B = 199L,
              seed = 1L, method = c("SM", "CM", "all"),
              weights = c(.40, .25, .25, .10), level = .05, by = 1L)

empirical_results(out_dir = NULL, source_dir = NULL)
}
\arguments{
  \item{data_dir}{Directory containing the two monthly CSV extracts
    \file{100_Portfolios_10x10.csv} and \file{F-F_Research_Data_5_Factors_2x3.csv}.
    The default uses the copies installed with this package. The first
    column in each file must be \code{Date} in YYYYMM format.}
  \item{panel_path}{Optional CSV file for the reconstructed monthly panel.}
  \item{Y}{Numeric matrix of excess returns, with periods in rows
    and assets in columns.}
  \item{F}{Numeric matrix of factors aligned with \code{Y}, excluding an
    intercept. Use \code{NULL} to fit a location model without factors.}
  \item{window}{One or more distinct positive integer window lengths.
    Each window must allow estimation of the chosen model.}
  \item{dates}{Optional strictly increasing vector of dates or labels.
    The default uses row indices.}
  \item{B}{Number of random sign draws per fit.}
  \item{seed}{Nonnegative integer seed for the first fit. Each subsequent
    window advances the seed by one, wrapping around at \eqn{2^{31}}.}
  \item{method}{Spatial median regression (\code{"SM"}) or the common spatial
    median (\code{"CM"}). Use \code{"all"} for the 18 rows from
    \code{\link{alpha_compare}} with common calibration and fixed paper weights.}
  \item{weights}{Four nonnegative Cauchy weights for orders 2, 4, 6 and
    infinity, passed to \code{\link{alpha_test}} for SM and CM.}
  \item{level}{Rejection threshold between zero and one.}
  \item{by}{Number of rows to move forward after each fit.}
  \item{source_dir}{Optional replication folder with the same layout as the installed archive.}
  \item{out_dir}{Optional output directory, created if necessary. The function
    writes \file{Table3.csv}, \file{Table4.csv}, \file{Figure5.pdf} and
    \file{Figure6.pdf}, replacing files of these names.}
}
\details{
\code{alpha_data} selects July 2009 through June 2024 and subtracts the
monthly risk-free rate from each portfolio return. All returns are
in percentage points. FF3 uses the first three columns of the five-factor
file, while FF5 uses all five. The archive and source links are documented in
\file{replication/DATA_SOURCES.md} in the installed package.

\code{rolling_alpha} fits \code{\link{alpha_test}} to each complete window,
in the order of the supplied window lengths and then in time order.
The first fit of each length starts at row one. It rejects for
\eqn{p \leq \mathrm{level}}. The dates in the output identify the first
and last observations used in the fit.

\code{empirical_results} uses only R and the bundled archive. It divides
the saved upper-tail counts by the number of draws plus one. It checks
all 1,054 fits and all 18 empirical methods against the saved probabilities.
Table 4 uses all 80-, 90-, 100- and 110-month windows at the five percent
level. For Figure 5, the function refits the least-squares models and checks
the residual kurtoses before binning the saved Gaussian tail probabilities.
Figure 6 uses the six spatial median tests in the 80-month FF5 windows and
labels each evaluation by the month after the last return in the window.
These summaries reuse the original random draws through the saved counts.
Fresh fits in \code{rolling_alpha} use R's random-number generator.
}
\value{
\code{alpha_data} returns a list containing a 180 by 100 excess-return matrix
\code{Y}, a 180 by 5 factor matrix \code{F}, a vector \code{dates} of class
\code{Date}, the monthly risk-free rate \code{RF} and the assembled data
frame \code{panel}.

\code{rolling_alpha} returns a list with six test columns (18 for the full comparison) in the matrix
\code{p.value}, rejection proportions by window length in
\code{rejection.rate}, the corresponding window lengths, dates and seeds
in \code{windows}, and the settings \code{level}, \code{method} and \code{B}.

\code{empirical_results} returns the matrices \code{table3} (full-sample
probabilities) and \code{table4} (percentages rounded to two decimals),
\code{rejections} (integer counts), \code{windows} (denominators),
\code{best} (an indicator matrix for column maxima, including ties),
\code{monthly} (all 1,054 fits with dates, factor count, number of draws
and 18 p-values, including the full sample and reference windows),
\code{figure5} (histogram counts), \code{figure6} (monthly probabilities),
\code{checks} (logical verification results) and \code{files} (output paths).
A mismatch with an archived result raises an error.
}
\source{
Kenneth R. French Data Library,
\url{https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html}.
The package uses monthly extracts from the
\href{https://github.com/a91quaini/SparsePortfolioSelection/tree/4115328241b298ede63f3d9b4797c94a61fe6932/data-raw/mebeme_ind_monthly}{archived portfolio and factor files}.
}
\examples{
d <- alpha_data()
dim(d$Y)
fits <- rolling_alpha(d$Y[1:45, 1:8], d$F[1:45, 1:3], window = 40,
                      dates = d$dates[1:45], B = 19, by = 5)
fits$p.value
results <- empirical_results()
results$table3[1:6, ]
results$table4[1:6, ]
}
