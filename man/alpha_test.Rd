\name{alpha_test}
\alias{alpha_test}
\alias{alpha_fit}
\alias{pqr_scale}
\alias{print.alpha_test}
\alias{print.alpha_fit}
\title{Spatial Median Tests of Jointly Zero Alphas}
\description{
Estimate intercepts in a linear factor model and test the joint null that
all intercepts are zero. One spatial median fit gives four marginal tests
and two adaptive Cauchy combinations. Calibration refits the median for
each draw of the wild bootstrap.
}
\usage{
alpha_test(Y, F = NULL, B = 199L, seed = 1L,
           method = c("SM", "CM"), weights = c(.40, .25, .25, .10),
           signs = NULL, tol = 1e-10, maxit = 500L, batch = 500L)

alpha_fit(Y, F = NULL, method = c("SM", "CM"),
          tol = 1e-10, maxit = 500L)

pqr_scale(E)

\method{print}{alpha_test}(x, ...)

\method{print}{alpha_fit}(x, ...)
}
\arguments{
  \item{Y}{Finite numeric matrix or data frame of excess returns, with
    \eqn{T} dates in rows and \eqn{N} assets in columns.}
  \item{F}{Finite numeric factor matrix or data frame with \eqn{T} rows
    in the same date order as \code{Y}. Supply the original factors
    without an intercept column. A vector specifies one factor and
    \code{NULL} specifies a model with only intercepts.}
  \item{B}{Positive integer number of sign draws. If omitted when
    \code{signs} is supplied, the number of rows of \code{signs} is used.}
  \item{seed}{Nonnegative integer for generating signs and breaking ties.
    With a fixed seed the calling random number state is restored on exit.
    Use \code{NULL} to consume the current random stream.}
  \item{method}{\code{"SM"} fits the projected intercept regressor.
    \code{"CM"} fits a common spatial median to the projected returns.}
  \item{weights}{Four nonnegative numbers in the order \code{L2},
    \code{L4}, \code{L6}, \code{Linf}, with positive sum. These weights
    are normalized to sum to one for the four-component combination.
    The two-component combination uses equal weights.}
  \item{signs}{Optional numeric matrix with \eqn{B} rows and \eqn{T}
    columns. Each row contains one value of \eqn{-1} or \eqn{1} per
    date, shared by all assets and tests. For bootstrap inference use
    independent draws of independent equiprobable signs.}
  \item{tol}{Positive convergence tolerance less than one. The observed
    fit checks the Euclidean norm of the change in scaled coordinates.
    Signed fits check the largest absolute change in the coefficients
    representing the center as a linear combination of scaled returns.}
  \item{maxit}{Positive integer iteration limit for each fit. Exceeding
    the limit raises an error.}
  \item{batch}{Maximum number of sign draws processed together. Smaller
    batches reduce the working memory used in the refits.}
  \item{E}{Finite numeric residual matrix, data frame or vector with at
    least two rows or entries.}
  \item{x}{An object returned by \code{alpha_test} or \code{alpha_fit}.}
  \item{...}{Reserved for print method compatibility.}
}
\details{
Let \eqn{M} be the orthogonal projector onto the complement of the
columns of \code{F}, \eqn{h=M1} the projected intercept and \eqn{Z=MY}
the projected returns. The design with an intercept must have full rank
and positive residual degrees of freedom. The factor means affect the
interpretation of the intercepts.

For each asset, \code{pqr_scale} returns the lower median of all
absolute pairwise differences across dates. The fits apply this function
to residuals from the regression on the factors and an intercept.
With \eqn{D} the diagonal matrix of these scales, the fitted center
minimizes
\deqn{\sum_{t=1}^T \| D^{-1}(Z_t-x_t a)\|_2}
over vectors \eqn{a}, with \eqn{x=h} for \code{"SM"} and \eqn{x=1}
for \code{"CM"}. Let \eqn{r_t} be the fitted residual norms and
\eqn{b=M(x_t/r_t)_t}. Self-normalized scores are
\deqn{U_i = \frac{\sum_t b_t Z_{ti}}{(\sum_t b_t^2 Z_{ti}^2)^{1/2}}.}
For the observed panel the returned scores are \eqn{cU_i}. Set
\eqn{m_t = \|D^{-1}Z_t\|_2^2/N} and solve \eqn{Kv=m} with
\eqn{K_{tu}=M_{tu}^2}. The adjustment is
\eqn{c=(\sum_t b_t^2 m_t/\sum_t b_t^2 v_t)^{1/2}}.
A singular system or nonpositive denominator gives \eqn{c=1}.
A zero pilot scale, collinear fit, zero residual norm or zero score
denominator gives zero scores for the affected fit. Inspect \code{status}
before interpreting a result from a degenerate observed panel.

Each bootstrap draw multiplies rows of \eqn{Z} by the supplied or
generated signs. The spatial median and projected weights are refitted
with \eqn{D} and \eqn{x} fixed. The adjustment applies only to the
observed panel. The statistics are the sums of second, fourth and sixth
powers and the largest squared score. In each column of the pooled
observed and bootstrap statistics, descending ranks divided by
\eqn{B+1} give upper-tail probabilities. Independent uniform variates
break ties. Each combination transforms the midpoint probabilities
\eqn{(r-1/2)/(B+1)} for ranks \eqn{r} with the cotangent of \eqn{\pi}
times the probability. Its weighted sum is calibrated by the same
upper-tail procedure. The \code{"CM"} option supports comparison with
a common center. The paper uses its supremum-norm component for this
comparison.
}
\value{
\code{pqr_scale} returns one numeric scale per column.
\code{alpha_fit} returns an object of class \code{alpha_fit} with
the following components.
\item{method, dimensions}{Method and counts of dates, assets and factors.}
\item{alpha, scores}{Fitted center in the original units and adjusted
  self-normalized scores. A failed fit before estimating the center
  returns a zero vector for \code{alpha}.}
\item{scales, adjustment}{Marginal scales and the observed adjustment.}
\item{h, projected.weights}{Projected intercept and projected weights.}
\item{iterations, status}{Observed iterations and \code{"ok"} or the
  reason for returning zero scores.}
\code{alpha_test} returns an object of classes \code{alpha_test} and
\code{alpha_fit} with these additional components.
\item{statistic}{Four observed marginal statistics.}
\item{bootstrap}{A matrix with \eqn{B} rows and four columns of signed
  marginal statistics in the same order.}
\item{p.value}{Six upper-tail probabilities named \code{L2}, \code{L4},
  \code{L6}, \code{Linf}, \code{L2inf} and \code{L246inf}.
  The last two combine orders two and infinity, and all four orders,
  respectively.}
\item{weights, B, seed}{Normalized four-component weights, sign draw count
  and random seed.}
Both print methods return their input invisibly.
}
\examples{
set.seed(2026)
factors <- matrix(rnorm(40 * 3), 40, 3)
returns <- factors \%*\% matrix(rnorm(3 * 60), 3, 60) +
    matrix(rnorm(40 * 60), 40, 60)
fit <- alpha_fit(returns, factors)
head(fit$alpha)
result <- alpha_test(returns, factors, B = 39, seed = 42)
result$p.value
pqr_scale(c(0, 1, 3, 10))
}
\keyword{htest}
