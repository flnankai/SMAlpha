"""Additional benchmarks. The sample seeds are identical to those of simulate.py."""
import argparse
from types import SimpleNamespace
import numpy as np
from simulate import batchrun,make_sample,B
from signtest import signtest
from topk import topk_both

def design_only(F,Y):
    # Same OLS residuals and intercept as Panel, without the unused PQR pilot.
    Q=np.linalg.qr(F,mode="reduced")[0]
    h=np.ones(len(F))-Q@Q.sum(0)
    z=Y-Q@(Q.T@Y)
    a=h@z/(h@h)
    return SimpleNamespace(E=z-np.outer(h,a),h=h,a=a,Q=Q,Z=z)

def samples(args):
    par,idx,lo,hi=args
    for i in range(lo,hi):
        F,Y,_=make_sample(par,idx,i)
        yield design_only(F,Y),idx,i

def task_lfm(args):
    obs=[]
    for p,idx,i in samples(args):
        r=np.random.default_rng([904713,idx,i])
        obs.append([signtest(p,None,r)])
    return np.array(obs)

def task_xz(args):
    obs=[]
    for p,idx,i in samples(args):
        r=np.random.default_rng([932746,idx,i])
        obs.append(topk_both(p,range(B),r))
    return np.array(obs)

def task_power(args):
    from zhou import fly_yyx_scores as power_scores
    return np.array([power_scores(p)[:2] for p,idx,i in samples(args)])

def py_original(p):
    """Pesaran and Yamagata (2024). Multiple-testing threshold, p=.05 and delta=1."""
    from scipy.special import ndtri,ndtr
    t,n=p.E.shape
    df=t-p.Q.shape[1]-1
    gram=p.E.T@p.E
    diag=gram.diagonal().copy()
    t2=p.a**2*(p.h@p.h)*df/diag
    gram/=np.sqrt(np.outer(diag,diag))
    quiet=np.abs(gram)<=ndtri(1.-.025/n)/np.sqrt(df)
    gram[quiet]=0.
    np.fill_diagonal(gram,0.)
    inflation=1.+np.sum(gram*gram)/n
    z=(t2.sum()*(df-2.)/df-n)/np.sqrt(2*n*(df-1.)/(df-4.)*inflation)
    return float(ndtr(-z))

def task_original(args):
    from lsq import lsq
    from obes import obes
    return np.asarray([[py_original(p),lsq(p),obes(p)] for p,idx,i in samples(args)])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('part',choices=['lfm','xz','power','original'])
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    batchrun({'lfm':task_lfm,'xz':task_xz,'power':task_power,'original':task_original}[args.part],args.part,args.workers)

