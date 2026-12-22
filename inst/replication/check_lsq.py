"""Independent checks of the least-squares power combination against the printed formulas."""
from types import SimpleNamespace
from numpy.testing import assert_allclose
from scipy.stats import norm, t as student_t, cauchy
import numpy as np
from lsq import lsq, lsq_components

def verify():
    rng=np.random.default_rng(7053)
    for T,N in [(80,120),(120,240)]:
        F=rng.normal(size=(T,3))+[.25,.15,.1]
        X=np.column_stack((np.ones(T),F))
        for scale in [np.ones(T),np.sqrt(3/rng.chisquare(3,size=T)),
                      rng.choice([1.,3.],size=T,p=[.9,.1])]:
            for s in [0,3,30]:
                Y=F.sum(1)[:,None]+scale[:,None]*rng.normal(size=(T,N))
                Y[:,:s]+=.1
                Q=np.linalg.qr(F)[0]
                h=np.ones(T)-Q@Q.sum(0)
                Z=Y-Q@(Q.T@Y)
                a=h@Z/(h@h)
                obj=SimpleNamespace(a=a,E=Z-np.outer(h,a),Q=Q,h=h)
                # Direct unrestricted regression using the full design.
                v=T-X.shape[1]
                b=np.linalg.lstsq(X,Y,rcond=None)[0]
                E=Y-X@b
                t=b[0]/np.sqrt(np.linalg.inv(X.T@X)[0,0]*np.sum(E**2,0)/v)
                R=np.corrcoef(E,rowvar=False)
                R[np.abs(R)<=norm.ppf(1-.05/(2*N))/np.sqrt(v)]=0.
                var=[
                     (2*R**2+(10*R**2+4*R**4)/v).sum()/N,
                     (72*R**2+24*R**4+(936*R**2+864*R**4+192*R**6)/v).sum()/N,
                     (4050*R**2+5400*R**4+720*R**6+
                      (101250*R**2+202500*R**4+114480*R**6+12960*R**8)/v).sum()/N]
                p=[norm.sf(np.sum(t**q-student_t.moment(q,v))/np.sqrt(N*u))
                   for q,u in zip([2,4,6],var)]
                p.append(1.-np.exp(-N*np.exp(-np.max(t**2)/2)/np.sqrt(np.pi*np.log(N))))
                ref=cauchy.sf(np.mean(np.tan(np.pi*(.5-np.array(p)))))
                assert_allclose(lsq_components(obj),p,atol=1.e-11)
                assert_allclose(lsq(obj),ref,atol=1.e-11)
    print("All four analytical p-values and the least-squares Cauchy combination verified.")

if __name__=='__main__':
    verify()
