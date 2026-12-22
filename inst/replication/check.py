"""Independent checks for the Gram implementation, equivariance, and p-value grid."""
import numpy as np
from numpy.testing import assert_allclose
from alpha import Panel,refit_test,refitted,statistics

def direct(panel, s, common=False):
    x=np.ones_like(panel.h) if common else panel.h
    z=panel.Z*s[:,None]
    a=x@z/(x@x)
    for _ in range(500):
        w=x/np.linalg.norm((z-np.outer(x,a))/panel.d,axis=1)
        a1=w@z/(w@x)
        if np.max(abs(a1-a))<1.e-12: break
        a=a1
    else: raise AssertionError("Direct iteration failed")
    b=w-panel.Q@(panel.Q.T@w)
    num=b@z
    den=np.sqrt((b*b)@(z*z))
    return statistics((num/den)[None,:])[0]

def check():
    rng=np.random.default_rng(7812)
    t,n=45,70
    Y=rng.normal(size=(t,n))/np.sqrt(rng.chisquare(3,t)[:,None])
    F=rng.normal(size=(t,3))+.35
    p=Panel(Y,F)
    s=rng.choice([-1.,1.],size=(99,t))
    for common in [False,True]:
        assert_allclose(refitted(p,s,common),np.vstack([direct(p,r,common) for r in s]),rtol=1.e-7)
    v,k,a=p.score()
    c=rng.uniform(.2,3,n)*rng.choice([-1.,1.],n)
    q=Panel((Y+F@rng.normal(size=(3,n)))*c,F)
    w,l,b=q.score()
    assert_allclose(w,v*np.sign(c),atol=1.e-9)
    assert_allclose(k,l,atol=1.e-11)
    assert_allclose(b,a*c,atol=1.e-9)
    u=rng.normal(size=n)
    shifted=Panel(Y+u,F)
    assert_allclose(shifted.d,p.d,atol=1.e-10)
    assert_allclose(shifted.score()[2],a+u,atol=1.e-9)
    none=Panel(Y,np.empty((t,0)))
    assert_allclose(none.score()[1],1.)
    assert_allclose(none.score()[0],none.score("CM")[0],atol=1.e-10)
    g=refit_test(p,s,rng)
    assert np.all((g>=.01)&(g<=1))
    assert_allclose(100*g,np.round(100*g))
    # Elliptical rows with constant or random radii independent of the factors.
    raw=rng.normal(size=(t,n))
    directions=raw/np.linalg.norm(raw,axis=1)[:,None]
    root=np.linalg.cholesky(.35**np.abs(np.subtract.outer(np.arange(n),np.arange(n))))
    for tau in [np.ones(t),np.where(rng.random(t)<.3,.7,1.4)]:
        err=np.sqrt(n)*tau[:,None]*(directions@root.T)*np.linspace(.3,1.9,n)
        panel=Panel(err+u+F@rng.normal(size=(3,n)),F)
        v,k,a=panel.score()
        r=np.linalg.norm((panel.Z-np.outer(panel.h,a))/panel.d,axis=1)
        w=panel.h/r
        b=w-panel.Q@(panel.Q.T@w)
        assert_allclose((a-u)*(panel.h@w),err.T@b,atol=1.e-8)
        assert_allclose(b@F,0.,atol=1.e-10)
        assert_allclose(refitted(panel,s[:5]),np.stack([direct(panel,x) for x in s[:5]]),rtol=1.e-7)
    line=Panel(np.outer(np.arange(t),np.arange(1.,n+1)),np.empty((t,0)))
    assert not np.any(line.score()[0]) and not np.any(refitted(line,s))
    print("All score, randomization and invariance checks passed.")
if __name__=="__main__":
    check()
