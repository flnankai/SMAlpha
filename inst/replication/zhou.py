"""FLY and YYX, sharing the positive-definite soft-thresholded correlation.

The YYX test is Yu, Yao and Xue (2024), Journal of Econometrics 239, 105458.
For the asymptotic formulas, see also Yu's Penn State dissertation (2021),
equations (3.2.5), (3.2.7)-(3.2.9). Here the covariance regularization is
chosen for comparability with FLY. We keep the YYX residual divisor T-p-1.
"""
import numpy as np
from scipy.special import log_ndtr, ndtr, gammaincc
from fanpe import fan_components


def yyx_pvalue(panel, wald_fly):
    """Asymptotic Fisher combination for a precomputed FLY Wald component."""
    T, N = panel.E.shape
    df = T - panel.Q.shape[1] - 1
    if df <= 0 or N < 2:
        raise ValueError("YYX requires positive residual degrees of freedom and N >= 2")
    # The correlation estimate is invariant to multiplying the covariance
    # by T/df. Rescale only the uncentered quadratic form by df/T.
    wald = (df / T) * wald_fly - ((T - df) / T) * np.sqrt(N / 2.0)
    rss = np.einsum('ti,ti->i', panel.E, panel.E)
    t2 = ((panel.h @ panel.h) * df) * panel.a**2 / rss
    logn = np.log(N)
    marginal = np.max(t2) - 2 * logn + np.log(logn)
    # Stable log(1 - F_0(marginal)), including the very far right tail.
    lograte = -0.5 * (marginal + np.log(np.pi))
    logtail = lograte if lograte < -36.0 else np.log(-np.expm1(-np.exp(lograte)))
    # One half of the Fisher statistic is Gamma(shape=2, scale=1) in the limit.
    return float(gammaincc(2., -log_ndtr(-wald) - logtail))


def fly_yyx(panel, signs=None, rng=None):
    """Return p-values (FLY, YYX), with one common correlation factorization."""
    wald, screening, _ = fan_components(panel)
    return float(ndtr(-(wald + screening))), yyx_pvalue(panel, wald)


def zhou(panel, signs=None, rng=None):
    """YYX alone. Neither analytic p-value requires signs or random draws."""
    return fly_yyx(panel, signs, rng)[1]


def _log_extreme_tail(centred):
    """Log survival of the squared-supremum extreme value law."""
    x = -0.5 * (centred + np.log(np.pi))
    return x if x < -36.0 else np.log(-np.expm1(-np.exp(x)))


def fly_yyx_scores(panel, signs=None, rng=None):
    """Return three lower-tail scores for calibration using independent nulls.

    Entries are -J_FLY, log(p_W*p_M) and its moment-corrected analogue.
    The last is a sensitivity analysis using the t-squared moments discussed
    in section 3.4.2 of Yu (2021). It multiplies the uncentered quadratic and
    marginal statistics by (df-2)/df, then uses sqrt((df-1)/(df-4)) to
    correct the standard deviation in the centered Wald term.
    """
    wald_fly, screening, _ = fan_components(panel)
    T, N = panel.E.shape
    df = T - panel.Q.shape[1] - 1
    if df <= 4 or N < 2:
        raise ValueError("The moment correction needs more than four residual degrees of freedom and N >= 2")
    wald = (df / T) * wald_fly - ((T - df) / T) * np.sqrt(N / 2.0)
    rss = np.einsum('ti,ti->i', panel.E, panel.E)
    largest = np.max(((panel.h @ panel.h) * df) * panel.a**2 / rss)
    logn = np.log(N)
    b = 2 * logn - np.log(logn)
    logprod = log_ndtr(-wald) + _log_extreme_tail(largest - b)
    d = (df - 2.) / df
    wald_c = (d * wald - (2. / df) * np.sqrt(N / 2.0)) / np.sqrt((df - 1.) / (df - 4.))
    logprod_c = log_ndtr(-wald_c) + _log_extreme_tail(d * largest - b)
    return float(-wald_fly - screening), float(logprod), float(logprod_c)
