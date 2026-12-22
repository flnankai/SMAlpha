\name{simulate_panel}
\alias{simulate_panel}
\alias{factor_parameters}
\alias{alpha_are}
\alias{order_cutoffs}
\alias{theory_results}
\title{Generate factor panels and evaluate radial efficiency and power cutoffs}
\description{Generate elliptical errors independent of observed factors,
return the factor parameters, and calculate asymptotic relative
efficiencies and signal cutoffs for the norm comparisons.}
\usage{
factor_parameters()

simulate_panel(T = 80L, N = 120L, p = 3L, law = c("N", "t3", "Mix"),
               dep = c("AR", "SAR"), s = 0L, energy = NULL, seed = 1L)

alpha_are(mean_inverse_radius, mean_squared_radius)

order_cutoffs(kappa2, kappa4, kappa6, scales = NULL,
              H = NULL, beta = NULL)

theory_results()
}
\arguments{
  \item{T}{Number of retained monthly observations, at least \code{p + 2}.}
  \item{N}{Number of assets, at least two.}
  \item{p}{Number of factors. Use three or five.}
  \item{law}{Error law. Use \code{"N"} for Gaussian errors, \code{"t3"} for
    a multivariate Student distribution with three degrees of freedom, or
    \code{"Mix"} for a normal scale mixture.}
  \item{dep}{Error dependence. Use \code{"AR"} for correlation
    \eqn{0.4^{|i-j|}} or \code{"SAR"} for the row-standardized neighbor
    design with spatial autoregressive coefficient 0.25.}
  \item{s}{Number of nonzero alphas, an integer from zero through \code{N}.}
  \item{energy}{Positive standardized signal parameter \eqn{a_0} for
    nonzero \code{s}. The paper's pilot values are used at 80 or 120
    observations. Specify this parameter at other sample lengths.
    Under the null the energy is zero.}
  \item{seed}{A nonnegative integer. The default and all supplied integer
    seeds preserve the caller's random state. Use \code{NULL} to advance
    the ambient R random stream.}
  \item{mean_inverse_radius, mean_squared_radius}{Positive numbers or
    equal-length vectors giving \eqn{E(R^{-1})} and \eqn{E(R^2)} under
    the same radial laws.}
  \item{kappa2, kappa4, kappa6}{Limits of the sums of the entrywise
    second, fourth and sixth powers of the correlation matrix divided
    by \eqn{N}. They must satisfy
    \eqn{\kappa_2 \ge \kappa_4 \ge \kappa_6 \ge 1}.}
  \item{scales}{Optional vector of positive marginal scatter scales.}
  \item{H}{Positive squared length of the intercept residual after
    projection off the factors. Supply together with \code{scales} and
    \code{beta} for cutoffs in return units.}
  \item{beta}{Positive mean inverse scaled radius.}
}
\details{
The autoregressive factors have GARCH innovations. Initial factor levels
and innovations are zero, initial variances equal \code{omega}, and the
first 50 dates are discarded. The conditional variances have a floor
of \eqn{10^{-8}}. Each loading is sampled independently from its
specified uniform interval. Marginal scales are equally spaced from
0.5 to 2. A single scale multiplier per date gives the Student or
mixture distribution. The mixture multiplies a Gaussian vector by
three with probability 0.1 and by one otherwise.

Under the alternative, the support is drawn uniformly without replacement,
the signs are independent and symmetric, and
\eqn{H\sum_i(\alpha_i/d_i)^2 = a_0\sqrt{N}}.
For the laws in the order \code{N}, \code{t3}, \code{Mix}, the pilot
values are (2.7, 3.9, 3.3) at \eqn{T=80} and (2.7, 3.7, 3.2) at
\eqn{T=120}. The generator uses R's random number stream. To recover
the numerical results from the original replications, use
\code{\link{simulation_results}}.

The radial efficiency is \eqn{\{E(R^{-1})\}^2 E(R^2)}, with the limit taken
as dimension increases for dimension-dependent laws. The two cutoffs
compare marginal power for common absolute standardized shifts at
orders two versus four and four versus six. Under independent identically
distributed radii, multiplying each cutoff by
\eqn{d_i / (\sqrt{H}\beta)} gives the corresponding reference value
in return units.
}
\value{
\code{factor_parameters()} returns the five rows of Table 1 as a data
frame, with separate lower and upper endpoints for the loading intervals.

\code{simulate_panel()} returns a list with return matrix \code{Y}, factor
matrix \code{F}, vector \code{alpha}, design information \code{H} and
intercept residual \code{h}, scatter scales \code{d}, \code{loadings},
\code{errors}, date-specific \code{multiplier}, \code{energy}, \code{seed}
and the remaining design arguments. Dates are rows of \code{Y},
\code{F} and \code{errors}. Assets are rows of \code{loadings}.

\code{alpha_are()} returns the vector of radial efficiency values.
\code{order_cutoffs()} returns the named vector \code{c24}, \code{c46}
in standardized units or a two-column matrix with one row per scale
in return units. \code{theory_results()} returns data frames \code{are}
and \code{cutoffs} for the three error laws and two dependence models.
}
\examples{
factor_parameters()
panel <- simulate_panel(p = 5L, law = "t3", dep = "SAR", s = 6L)
with(panel, H * sum((alpha / d)^2) / sqrt(N))
alpha_are(sqrt(8 / (3 * pi)), 3)
order_cutoffs(1, 1, 1)
theory_results()
}
