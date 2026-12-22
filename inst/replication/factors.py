"""Factor process and loading distributions. Dates are rows."""
import numpy as np
from fast import garchpath
rho=np.array([-.1,.2,-.2,.1733,.1492])
omega=np.array([20.25,6.33,5.98,5.2522,4.2170])
arch=np.array([.31,.21,.10,.2183,.1679])
garch=np.array([.61,.70,-.31,.7370,.7893])
low=np.array([.3,-1.,-.6,-1.,-1.])
high=np.array([1.8,1.,.9,1.,1.])
def factors(t,p,rng):
    if p not in (3,5):
        raise ValueError('Use three or five factors.')
    z=rng.standard_normal((t+50,p))
    if garchpath is not None:
        garchpath(z,t+50,p,rho,omega,arch,garch)
        return z[50:]
    f=np.empty_like(z)
    # Initialize lagged innovation and factor at zero and variance at omega.
    a,b,w,r=arch[:p],garch[:p],omega[:p],rho[:p]
    c=w*(1.-a-b)
    vprev=np.zeros(p)
    h=w
    e=np.zeros(p)
    for j,eps in enumerate(z):
        h=np.maximum(c+a*(e*e)+b*h,1.e-8)
        e=np.sqrt(h)*eps
        f[j]=r*vprev+e
        vprev=f[j]
    return f[50:]
def loadings(n,p,rng):
    return rng.uniform(low[:p],high[:p],size=(n,p))
