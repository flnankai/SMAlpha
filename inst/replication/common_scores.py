"""Compute test statistics on the observed panel and common restricted-residual sign draws."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import argparse,time
from pathlib import Path
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.special import ndtri
from download_data import fetch,START,END
from alpha import Panel,refitted,statistics
from topk import xz_sums
from signtest import _q,_split_trace
from obes import obes_score
from fanpe import fan_components

LENGTHS=(60,80,90,100,110,120)
FOCUS=(80,90,100,110)
FIXED=[(180,0),(60,0),(60,60),(60,120)]
B_FIXED=9999
B_ROLL=1999
XCOLS=['PY','LS2','LS4','LS6','FLLM']+['XZ%d'%q for q in range(1,11)]+['FLY','Wald','LFM_Q','LFM_trace','OB']
def data(root):
    fetch(root)
    def read(f):
        return pd.read_csv(Path(root)/f,index_col=0).loc[START:END]
    M=read('F-F_Research_Data_5_Factors_2x3.csv')
    Y=read('100_Portfolios_10x10.csv').sub(M.RF,axis=0)
    F=M[['Mkt-RF','SMB','HML','RMW','CMA']]
    assert Y.shape==(180,100) and F.shape==(180,5) and Y.index.equals(F.index)
    assert np.isfinite(Y.values).all() and np.isfinite(F.values).all()
    return Y,F

def cells():
    return [(180,0,m) for m in (3,5)]+[(t,u,m) for t in LENGTHS for u in range(181-t) for m in (3,5)]
def spec(key):
    t,u,m=key
    if (t,u) in FIXED:return B_FIXED,[318201,FIXED.index((t,u)),m]
    return B_ROLL,[318201,10,t,u,m]
def cache_path(folder,key):
    return Path(folder)/('w%03d_s%03d_p%d.npy'%key)

def ls_scores(panel):
    # Same standardizations as py_original() and lsq_components(), before tail conversion.
    E=panel.E
    t,n=E.shape
    v=t-panel.Q.shape[1]-1
    G=E.T@E
    ss=G.diagonal().copy()
    assert (ss>0).all()
    z=panel.a**2*(panel.h@panel.h)*v/ss
    z2=z*z
    G/=np.sqrt(np.outer(ss,ss))
    np.fill_diagonal(G,1.)
    r=G[np.abs(G)>ndtri(1-.025/n)/np.sqrt(v)]**2
    r4=r*r
    a,b,c,d=r.sum()/n,r4.sum()/n,(r4@r)/n,(r4@r4)/n
    py=(z.sum()*(v-2)/v-n)/np.sqrt(2*n*(v-1)/(v-4)*a)
    mu2=v/(v-2)
    mu4=3*mu2*v/(v-4)
    mu6=5*mu4*v/(v-6)
    q2=2*a+(10*a+4*b)/v
    q4=72*a+24*b+(936*a+864*b+192*c)/v
    q6=4050*a+5400*b+720*c+(101250*a+202500*b+114480*c+12960*d)/v
    return [py,(z.sum()-n*mu2)/np.sqrt(n*q2),(z2.sum()-n*mu4)/np.sqrt(n*q4),
            (z2@z-n*mu6)/np.sqrt(n*q6),z.max()]

def external(panel):
    t,n=panel.E.shape
    v=t-panel.Q.shape[1]-1
    ls=ls_scores(panel)
    # xz_sums uses only row zero with nboot=0. The outer signs replace the Gaussian draws.
    top=xz_sums(panel,0,empty,10)[0]
    w,scr,_=fan_components(panel)
    wy=(v/t)*w-((t-v)/t)*np.sqrt(n/2)
    q,d=_q(panel.Z,panel.h)
    trace=_split_trace(panel.Z/np.sqrt(d),panel.Q,panel.h)
    ob=obes_score(panel)
    return [*ls,*top,w+scr,wy,q,trace,ob]
empty=np.random.default_rng(0)

def ext_chunk(task):
    Z,Q,h,S=task
    H=h@h
    p=SimpleNamespace(Q=Q,h=h)
    ans=np.empty((len(S),len(XCOLS)))
    for i,s in enumerate(S):
        y=s[:,None]*Z
        p.Z=y-Q@(Q.T@y)
        p.a=h@p.Z/H
        p.E=p.Z-np.outer(h,p.a)
        ans[i]=external(p)
    return ans

def spatial(p,S,common=False):
    V,k,_=p.score('CM' if common else 'SM')
    if common: O=statistics(k*V.sum(0,keepdims=True))
    else: O=statistics(V.sum(0,keepdims=True))*k**np.array([2,4,6,2])
    D=[refitted(p,s,common=common) for s in np.array_split(S,(len(S)+499)//500)]
    return np.vstack([O]+D)

def compute(y,f,key,folder,pool=None):
    t,u,m=key
    dest=cache_path(folder,key)
    if dest.exists():return
    b,seed=spec(key)
    p=Panel(y[u:u+t],f[u:u+t,:m])
    rng=np.random.default_rng(seed)
    S=rng.choice([-1.,1.],size=(b,t))
    slices=np.array_split(S,(b+99)//100) if pool else [S]
    tasks=[(p.Z,p.Q,p.h,z) for z in slices]
    res=pool.map(ext_chunk,tasks) if pool else map(ext_chunk,tasks)
    primary=spatial(p,S)
    cm=spatial(p,S,True)
    ext=np.vstack([np.asarray(external(p))[None,:]]+list(res))
    values=np.column_stack((primary,cm,ext))
    assert values.shape==(b+1,8+len(XCOLS)) and np.isfinite(values).all()
    with open(str(dest)+'.part','wb') as stream:np.save(stream,values)
    Path(str(dest)+'.part').replace(dest)
def onecell(task):
    key,folder=task
    compute(y,f,key,folder)
    return key

def init(a,b):
    global y,f
    y,f=a,b

def run(root,folder,workers,block):
    Y,F=data(root)
    Path(folder).mkdir(exist_ok=True,parents=True)
    clock=time.monotonic()
    with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(Y.values,F.values)) as pool:
        if block in ('fixed','all'):
            for t,u in FIXED:
                for m in (3,5):
                    key=(t,u,m)
                    compute(Y.values,F.values,key,folder,pool)
                    print('Fixed',key,round(time.monotonic()-clock,1),flush=True)
        if block in ('rolling','all'):
            rest=[key for key in cells() if key[:2] not in FIXED]
            for j,key in enumerate(pool.map(onecell,[(k,folder) for k in rest])):
                print('Rolling',j+1,key,round(time.monotonic()-clock,1),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',default='data')
    ap.add_argument('--cache',default='runs/common')
    ap.add_argument('--workers',type=int,default=8)
    ap.add_argument('--block',choices=['fixed','rolling','all'],default='all')
    a=ap.parse_args()
    run(a.data,a.cache,a.workers,a.block)
