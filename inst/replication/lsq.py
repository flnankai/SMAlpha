"""Zhao, Ma and Feng (2026), J. Econometrics, 258, 106336.
Four-way least squares Cauchy test. Equation numbers refer to arXiv:2603.29764.
"""
import numpy as np
from scipy.special import ndtr, ndtri

def lsq_components(panel):
    """Return p-values for orders 2,4,6,infinity, using analytical calibration."""
    t,n=panel.E.shape
    v=t-panel.Q.shape[1]-1
    if v<=12 or n<2:
        raise ValueError("The benchmark requires v>12 and at least two assets")
    gram=panel.E.T @ panel.E
    ss=gram.diagonal()
    if np.any(ss<=0):
        raise ValueError("Positive residual variances are required")
    # Marginal t statistics squared. Center the power sums at exact t_v moments.
    x=panel.a**2*(panel.h@panel.h)*v/ss
    y=x*x
    mu2=v/(v-2)
    mu4=3*mu2*v/(v-4)
    mu6=5*mu4*v/(v-6)
    q=np.array([x.sum()-n*mu2,y.sum()-n*mu4,y@x-n*mu6])/np.sqrt(n)
    # Section 2.1: threshold absolute residual correlations at
    # Phi^{-1}(1 - 0.05/(2*N)) / sqrt(v). Retain the unit diagonal.
    inv=1/np.sqrt(ss)
    gram*=inv[:,None]
    gram*=inv[None,:]
    np.fill_diagonal(gram,1.)
    tau=ndtri(1-.025/n)/np.sqrt(v)
    keep=np.abs(gram)>tau
    np.fill_diagonal(keep,True)
    r=gram[keep]**2
    r4=r*r
    a,b,c,d=r.sum()/n,r4.sum()/n,(r4@r)/n,(r4@r4)/n
    # First-order variance corrections from (3), with both off-diagonal triangles.
    var=np.array([2*a+(10*a+4*b)/v,
                  72*a+24*b+(936*a+864*b+192*c)/v,
                  4050*a+5400*b+720*c+(101250*a+202500*b+114480*c+12960*d)/v])
    p=ndtr(-q/np.sqrt(var))
    extreme=x.max()-2*np.log(n)+np.log(np.log(n))
    pinf=-np.expm1(-np.exp(-.5*extreme)/np.sqrt(np.pi))
    return np.array([p[0],p[1],p[2],pinf])

def lsq(panel):
    """Equal weights on the four p-values and standard Cauchy calibration (4)."""
    p=lsq_components(panel)
    # Use complementary arguments near 1, and the reciprocal-tail identity.
    u=np.clip(np.minimum(p,1.-p),1.e-300,.5)
    score=np.mean(np.where(p<=.5,1.,-1.)/np.tan(np.pi*u))
    return float(np.arctan2(1.,score)/np.pi)

