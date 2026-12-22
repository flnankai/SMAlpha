"""Run with OPENBLAS_NUM_THREADS=1. Random streams indexed by scenario and replication."""
import numpy as np
from fast import ar1
from alpha import Panel,names,refit_test
from concurrent.futures import ProcessPoolExecutor
import time,argparse
B=199
master=981469
from factors import factors,loadings
from functools import lru_cache
@lru_cache(None)
def sar_root(n,psi=.25):
    # Row-standardized nearest-neighbor autoregression with constant innovation scale.
    w=np.eye(n,k=1)+np.eye(n,k=-1)
    w/=w.sum(axis=1,keepdims=True)
    b=np.linalg.solve(np.eye(n)-psi*w,np.eye(n))
    return b/np.linalg.norm(b,axis=1,keepdims=True)
def sample(t,n,law,dep,rng,p=3):
    F=factors(t,p,rng)
    Bmat=loadings(n,p,rng)
    G=rng.normal(size=(t,n))
    if dep=='AR' and ar1 is not None: ar1(G,t,n)
    elif dep=='AR':
        for j in range(1,n): G[:,j]=.4*G[:,j-1]+np.sqrt(.84)*G[:,j]
    elif dep=='SAR':
        G=G@sar_root(n).T
    else:
        raise ValueError(dep)
    if law=='N': tau=np.ones(t)
    if law=='t3': tau=np.sqrt(3/rng.chisquare(3,size=t))
    if law=='Mix': tau=1.+2.*(rng.random(t)<.1)
    d=np.linspace(.5,2.,n)
    Y=F@Bmat.T+G*tau[:,None]*d
    return F,Y,d
designs=[(3,'AR'),(3,'SAR'),(5,'AR'),(5,'SAR')]
def scenarios():
    for t,n in [(120,240),(80,120)]:
        for p,dep in designs:
            for law in ['N','t3','Mix']:
                yield t,n,law,dep,0,p,2000
        for p,dep in designs:
            for law in ['N','t3','Mix']:
                for s in [1,2,3,4,6,9,12,18,24,40,60,120]+([240] if n==240 else []):
                    yield t,n,law,dep,s,p,1000
def energy(t,law):
    from pilot_values import multipliers
    return multipliers[t][law]

def make_sample(par,idx,i):
    t,n,law,dep,s,nf,reps=par
    rng=np.random.default_rng(np.random.SeedSequence([master,idx,i]))
    F,Y,d=sample(t,n,law,dep,rng,nf)
    if s:
        Q=np.linalg.qr(F)[0]
        H=t-np.sum(Q.sum(0)**2)
        I=rng.choice(n,s,replace=False)
        Y[:,I]+=rng.choice([-1.,1.],s)*d[I]*np.sqrt(energy(t,law)*np.sqrt(n)/(s*H))
    return F,Y,rng

def task(args):
    par,idx,lo,hi=args
    t,n,law,dep,s,nf,reps=par
    total=[]
    for i in range(lo,hi):
        F,Y,rng=make_sample(par,idx,i)
        p=Panel(Y,F)
        S=rng.choice([-1.,1.],size=(B,t))
        v=refit_test(p,S,rng)
        df=t-nf-1
        tstat=p.a*np.linalg.norm(p.h)/np.sqrt((p.E*p.E).sum(0)/df)
        # Feng, Lan, Liu and Ma (2022). Unrestricted OLS intercept t statistics.
        g=np.max(tstat*tstat)-2*np.log(n)+np.log(np.log(n))
        flm=-np.expm1(-np.exp(-g/2)/np.sqrt(np.pi))
        total.append(np.r_[v,flm])
    return np.stack(total)

core_names=['SM_'+p for p in names]+['FLLM']
def batchrun(fn,part,workers):
    from pathlib import Path
    start=time.time()
    dest=Path('runs')/part
    dest.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for j,par in enumerate(scenarios()):
            path=dest/('%02d.npy'%j)
            if path.exists(): continue
            r=par[-1]
            jobs=[(par,j,i,min(i+10,r)) for i in range(0,r,10)]
            ans=np.vstack(list(pool.map(fn,jobs)))
            assert len(ans)==r and np.isfinite(ans).all()
            np.save(path,ans)
            print(round(time.time()-start,1),j,par,ans.shape,flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    batchrun(task,'core',args.workers)
