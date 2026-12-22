"""Small-sample reference checks for Xia and Zhang's transformed top-k procedure."""
import numpy as np
from numpy.testing import assert_allclose
from types import SimpleNamespace
from topk import xz_precision, _numpy_glasso, xz_sums, topk_both

def run():
    rng=np.random.default_rng(96821)
    t,n=44,52
    f=rng.normal(size=(t,3))+.3
    q=np.linalg.qr(f)[0]
    h=np.ones(t)-q@q.sum(0)
    H=h@h
    fe=f-f.mean(0)
    u=1+f.mean(0) @ np.linalg.solve(fe.T@fe/t,f.mean(0))
    assert_allclose(t/H,u)
    for law in ['N','t3','Mix']:
        for extreme in [False,True]:
            e=rng.normal(size=(t,n))
            for j in range(1,n):
                e[:,j]=.6*e[:,j-1]+.8*e[:,j]
            if law=='t3':
                e*=np.sqrt(3/rng.chisquare(3,size=t))[:,None]
            if law=='Mix':
                e*=rng.choice([1.,3.],p=[.9,.1],size=t)[:,None]
            if extreme: e[0]*=25.
            f_design=np.column_stack([np.ones(t),f])
            y=e.copy()
            y[:,0]+=1.1
            beta=np.linalg.lstsq(f_design,y,rcond=None)[0]
            a=beta[0];e=y-f_design@beta
            p=SimpleNamespace(E=e,h=h,a=a)
            se=np.sqrt(np.sum(e**2,axis=0)*u)/t
            screen=np.abs(a)>np.sqrt(np.log(n))*np.log(np.log(t))*se
            us=y-f@beta[1:]-a*screen
            v=us.T@us/t
            d=np.sqrt(v.diagonal())
            r=v/np.outer(d,d)
            rho=1.5*np.sqrt(np.log(n)/t)
            k=xz_precision(r,rho)
            if not extreme: assert_allclose(_numpy_glasso(r,rho,1e-6),k,atol=3e-6)
            assert np.linalg.eigvalsh(k)[0]>0
            inv=np.linalg.inv(k)
            grad=r-inv
            assert_allclose(np.diag(grad),0.,atol=1.e-5)
            assert np.abs(grad).max()<rho+1.e-5
            active=(np.abs(k)>1.e-6)&(~np.eye(n,dtype=bool))
            assert_allclose(grad[active]+rho*np.sign(k[active]),0.,atol=1.e-5)
            gamma=k/np.outer(d,d)
            seed=4827
            z=np.vstack([a,np.sqrt(u)/t*np.random.default_rng(seed).normal(size=(199,t))@e])
            scores=t*(z@gamma)**2/np.diag(gamma)
            truth=np.sort(scores,axis=1)[:,::-1][:,:10].cumsum(1)
            obs=xz_sums(p,199,np.random.default_rng(seed))
            assert_allclose(obs,truth,rtol=3.e-6)
            std=(truth-truth[1:].mean(0))/truth[1:].std(0)
            stat=std.max(1)
            ref=(np.mean(truth[:,4]>=truth[0,4]),np.mean(stat>=stat[0]))
            assert_allclose(topk_both(p,range(199),np.random.default_rng(seed)),ref)
    print('Top-k solver, KKT conditions, multiplier statistics, fixed and adaptive ranks verified.')

if __name__=='__main__': run()
