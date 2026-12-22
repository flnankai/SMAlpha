"""Check the factor recursion, two scatter designs and all 16 scores on stored panels."""
import numpy as np
from factors import factors,loadings,rho,arch,garch,omega,low,high
from simulate import sar_root,scenarios,task
from compete import task_lfm,task_xz,task_power,task_original
from crossed import one
from obes import with_adaptive

def verify():
    for p in (3,5):
        for t in (80,120):
            seed=98201+t+p
            gen=np.random.default_rng(seed)
            x=factors(t,p,gen)
            b=loadings(100,p,gen)
            z=np.random.default_rng(seed).standard_normal((t+50,p))
            for j in range(p):
                path=[]
                f=e=0.
                h=omega[j]
                for zz in z[:,j]:
                    h=max(1.e-8,(1.-arch[j]-garch[j])*omega[j]+arch[j]*(e*e)+garch[j]*h)
                    e=np.sqrt(h)*zz
                    f=rho[j]*f+e
                    path.append(f)
                np.testing.assert_allclose(x[:,j],path[50:])
                assert (b[:,j]>=low[j]).all() and (b[:,j]<=high[j]).all()
    for n in (120,240):
        a=np.eye(n)
        for j in range(1,n):
            a[j]=.4*a[j-1]+np.sqrt(.84)*a[j]
        np.testing.assert_allclose(a@a.T,.4**np.abs(np.subtract.outer(np.arange(n),np.arange(n))),atol=1.e-14)
        b=sar_root(n)
        w=np.eye(n,k=1)+np.eye(n,k=-1)
        w/=w.sum(1)[:,None]
        g=np.linalg.inv(np.eye(n)-.25*w)
        cov=g@g.T
        corr=cov/np.sqrt(np.outer(cov.diagonal(),cov.diagonal()))
        np.testing.assert_allclose(b@b.T,corr,atol=1.e-12)
        assert np.linalg.eigvalsh(corr)[0]>0
    sc=list(scenarios())
    with np.load('main_scores.npz') as z:
        for j,par in enumerate(sc):
            t,n,law,dep,s,p,nrep=par
            if s not in (0,n): continue
            idx=j%47
            args=(par,j,idx,idx+1)
            u=task(args)[0]
            ref=np.r_[u[:6],task_original(args)[0],u[6],task_xz(args)[0],
                      task_power(args)[0],task_lfm(args)[0]]
            np.testing.assert_allclose(one(par,j,idx),ref,atol=1.e-10)
            np.testing.assert_allclose(z['cell%02d'%j][idx],with_adaptive(ref[None,:])[0],atol=1.e-7)
    print('The factor recursions, covariance standardization and paired method checks passed.')

if __name__=='__main__': verify()
