"""Fan, Liao and Yao (2015, Econometrica 83, 1497–1541), Sections 4 and 6.1.

The OLS residual covariance uses divisor T. As in the original simulations we
soft-threshold off-diagonal correlations. The numerical tuning choice here
is C=2 with increments of 0.25 if needed for positive definiteness.
"""
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.special import ndtr


def fan_components(panel):
    """Return the standardized feasible Wald term, screening term and C."""
    E = panel.E
    T, N = E.shape
    H = panel.h @ panel.h
    covariance = (E.T @ E) / T
    scale = np.sqrt(covariance.diagonal())
    if np.any(scale <= 0) or H <= 0:
        raise ValueError("FLY requires positive residual variances and intercept information")
    x = np.sqrt(H) * panel.a / scale
    threshold = np.log(np.log(T)) * np.sqrt(np.log(N))
    selected = x[np.abs(x) > threshold]
    screening = np.sqrt(N) * (selected @ selected)
    # The quadratic form in x uses the thresholded correlation matrix.
    # This is equivalent to thresholding s_ij at C sqrt(s_ii s_jj log N/T).
    corr = covariance / scale[:, None] / scale[None, :]
    absolute = np.abs(corr)
    unit = np.sqrt(np.log(N) / T)
    C = 2.0
    while True:
        tau = C * unit
        if tau >= 1.0 or N == 1:
            quadratic = x @ x
            break
        R = np.maximum(absolute - tau, 0.0)
        np.copysign(R, corr, out=R)
        np.fill_diagonal(R, 1.0)
        try:
            factor = cholesky(R, lower=True, check_finite=False, overwrite_a=True)
        except np.linalg.LinAlgError:
            C += 0.25
            continue
        v = solve_triangular(factor, x, lower=True, check_finite=False)
        quadratic = v @ v
        break
    wald = (quadratic - N) / np.sqrt(2.0 * N)
    return float(wald), float(screening), C


def fanpe(panel, signs=None, rng=None):
    """Upper standard normal p-value. The test uses no sign or random draws."""
    wald, screening, _ = fan_components(panel)
    return float(ndtr(-(wald + screening)))
