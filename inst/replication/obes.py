"""Zhao, Feng, Wang and Wang (2026), Oxford Bulletin of Economics and Statistics.

Joint diagonal spatial median on restricted returns, then Gumbel calibration.
Published version, doi:10.1111/obes.70080, Algorithm 1, (3)-(5) and (8).
Equation (5) uses the squared mean inverse radius in both places.
"""
import numpy as np


def _obes_fit(z, tol=1.e-8):
    t,n = z.shape
    theta = z.mean(axis=0)
    diag = z.var(axis=0)
    diag /= diag.mean()
    for _ in range(500):
        resid = z-theta
        sq = resid*resid
        r2 = sq @ (1./diag)
        if not (r2.min()>0.):
            raise ArithmeticError("Singular OBES fitted radius")
        r = np.sqrt(r2)
        w = 1./r
        delta = (w @ resid)/w.sum()
        # Simultaneous update, using directions at the same iterate.
        dnew = (n/t)*((1./r2) @ sq)
        if max(np.max(np.abs(delta)/np.sqrt(diag)),
               np.max(np.abs(dnew/diag-1.))) < tol:
            return theta,diag,r
        theta += delta
        diag = dnew/dnew.mean()
    raise ArithmeticError("OBES spatial median and diagonal iteration failed")


def obes_score(panel):
    """Centered, upper-tailed statistic."""
    t,n = panel.Z.shape
    theta,diag,r = _obes_fit(panel.Z)
    kappa = 1.-(panel.h @ panel.h)/t
    inv = 1./r
    m = inv.mean()
    den = 1.-2.*kappa*m*r.mean()+kappa*m*m*(r*r).mean()
    if not (den>0.):
        raise ArithmeticError("Nonpositive OBES normalization denominator")
    zeta = n*m*m/den
    return float(t*zeta*np.max(theta*theta/diag)-2.*np.log(n)+np.log(np.log(n)))


def obes(panel):
    """Original asymptotic upper-tail p-value."""
    return float(-np.expm1(-np.exp(-.5*obes_score(panel))/np.sqrt(np.pi)))


def obes_adaptive(p_lfm, p_inf):
    """Zhao et al., Section 3. Use the two original, paired marginal p-values.

    Each cotangent enters with weight 1/2 only below 1/2.  Use the
    standard Cauchy upper tail. atan2 avoids subtracting nearly equal
    numbers for small p-values. No empirical size matching occurs here.
    """
    left, right = np.broadcast_arrays(np.asarray(p_lfm, float),
                                       np.asarray(p_inf, float))
    def positive_cot(p):
        if not (np.isfinite(p) & (p>=0.) & (p<=1.)).all():
            raise ValueError('OBES components must be probabilities')
        v = np.zeros_like(p)
        np.divide(.5, np.tan(np.pi*np.minimum(p,.5)), out=v,
                  where=(p>0.) & (p<.5))
        return np.where(p==0., np.inf, v)
    score = positive_cot(left) + positive_cot(right)
    return np.arctan2(1., score)/np.pi


def with_adaptive(scores):
    """Append the OBES combination to the original 15-column score matrix."""
    x = np.asarray(scores)
    if x.ndim!=2 or x.shape[1]!=15:
        raise ValueError('Expected the original 15 test scores per replication')
    return np.column_stack((x, obes_adaptive(x[:,14], x[:,8])))
