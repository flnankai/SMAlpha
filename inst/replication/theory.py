"""Evaluate the general radial efficiency and marginal order cutoffs in Section 4."""
from math import sqrt,pi
import numpy as np
from scipy.optimize import brentq

def relative_efficiency(mean_inverse_radius, mean_squared_radius):
    """Supply E[1/R_N] and E[R_N^2] for the same law. Take limits as N increases."""
    if mean_inverse_radius<=0 or mean_squared_radius<=0:
        raise ValueError("Both radial moments must be positive.")
    return mean_inverse_radius**2 * mean_squared_radius

def order_cutoffs(kappa2,kappa4,kappa6):
    """Return the two crossings in absolute standardized alpha units."""
    if not kappa2>=kappa4>=kappa6>=1:
        raise ValueError("Use the limits of N^{-1} sum_ij rho_ij^d, d=2,4,6.")
    s4=sqrt(72*kappa2+24*kappa4)
    s6=sqrt(4050*kappa2+5400*kappa4+720*kappa6)
    v=sqrt(36+12*kappa4/kappa2)-6
    w=brentq(lambda u:(u*u+15*u+45)/(6+u)-s6/s4,0,100)
    return sqrt(v),sqrt(w)

def alpha_cutoffs(scales,H,beta,kappas):
    """Convert both crossings to return units under i.i.d. radii independent of F."""
    if H<=0 or beta<=0 or np.any(np.asarray(scales)<=0):
        raise ValueError("H, beta and the marginal scales must be positive.")
    return np.asarray(scales)[...,None]*np.asarray(order_cutoffs(*kappas))/(sqrt(H)*beta)

if __name__=='__main__':
    # Limiting moments of the normalized radius tau_N for the three simulation laws.
    for name,b,m2,result in [('Gaussian',1,1,1),('t3',sqrt(8/(3*pi)),3,8/pi),
                            ('Mixture',.9+.1/3,.9+.1*9,196/125)]:
        are=relative_efficiency(b,m2)
        np.testing.assert_allclose(are,result)
        print(f'{name}   ARE = {are:.6f}')
    # Infinite-chain spatial autoregression. Endpoint effects vanish in the trace averages.
    h=np.arange(1,100)
    v=np.sqrt(1-.25**2)
    rho=(.25/(1+v))**h*(1+h*v)
    for design,k,expected in [
          ('AR',tuple((1+.4**d)/(1-.4**d) for d in (2,4,6)),(.848,1.394)),
          ('SAR',tuple(1+2*np.sum(rho**d) for d in (2,4,6)),(.913,1.479))]:
        a,b=order_cutoffs(*k)
        assert (round(a,3),round(b,3))==expected
        print(f'{design}   a24 = {a:.3f}, a46 = {b:.3f}')
