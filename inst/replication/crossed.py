"""Paired AR and SAR comparisons. Save 15 base scores and compute OBES jointly for all 16 tests."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse,time
import numpy as np
from simulate import scenarios,make_sample,B,Panel,refit_test
from obes import with_adaptive
from compete import py_original,signtest,topk_both
from zhou import fly_yyx_scores
from lsq import lsq
from obes import obes

def one(par,idx,i,sampler=make_sample,xzseed=932746,lfmseed=904713):
    t,n=par[:2]
    F,Y,rng=sampler(par,idx,i)
    p=Panel(Y,F)
    S=rng.choice([-1.,1.],size=(B,t))
    sm=refit_test(p,S,rng)
    ts=p.a*np.linalg.norm(p.h)/np.sqrt((p.E*p.E).sum(0)/(t-F.shape[1]-1))
    g=np.max(ts*ts)-2*np.log(n)+np.log(np.log(n))
    flm=-np.expm1(-np.exp(-g/2)/np.sqrt(np.pi))
    orig=[py_original(p),lsq(p),obes(p)]
    top=topk_both(p,range(B),np.random.default_rng([xzseed,idx,i]))
    pe=fly_yyx_scores(p)[:2]
    lfm=signtest(p,None,np.random.default_rng([lfmseed,idx,i]))
    return np.r_[sm,orig,flm,top,pe,lfm]
def batch(spec):
    par,j,lo,hi=spec
    return np.stack([one(par,j,i) for i in range(lo,hi)])
def run(start,stop,workers,base=None):
    sc=list(scenarios())
    path=Path('runs/full')
    path.mkdir(exist_ok=True,parents=True)
    elapsed=time.monotonic()
    out={}
    if base:
        with np.load(base) as old:
            for j in range(start): out['cell%02d'%j]=old['cell%02d'%j]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for j in range(start,stop):
            par=sc[j]
            r=par[-1]
            name=path/('%02d.npy'%j)
            if not name.exists():
                jobs=[(par,j,i,min(i+10,r)) for i in range(0,r,10)]
                a=np.vstack(list(pool.map(batch,jobs)))
                assert a.shape==(r,15) and np.isfinite(a).all()
                np.save(name,a)
            out['cell%02d'%j]=with_adaptive(np.load(name))
            print(round(time.monotonic()-elapsed,1),j,par,flush=True)
    if len(out)==len(sc):
        np.savez_compressed('main_scores.npz',**out)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int,default=len(list(scenarios())))
    parser.add_argument('--base')
    args=parser.parse_args()
    run(args.start,args.stop,args.workers,args.base)
