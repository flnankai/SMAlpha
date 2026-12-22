"""Null performance of the common empirical sign calibration. No estimated size quantiles."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from types import SimpleNamespace
import argparse,time
from simulate import scenarios,make_sample,B
from common_scores import external,XCOLS,ls_scores,fan_components,_q,_split_trace,obes_score
from alpha import Panel
from topk import xz_sums

CELLS={j:c for j,c in enumerate(scenarios()) if c[4]==0}
assert len(CELLS)==24 and B==199
def inputs(j,i):
    F,Y,rng=make_sample(CELLS[j],j,i)
    Q=np.linalg.qr(F,mode='reduced')[0]
    h=np.ones(len(F))-Q@Q.sum(0)
    Z=Y-Q@(Q.T@Y)
    S=rng.choice([-1.,1.],size=(B,len(F)))
    return Z,Q,h,S

def raw(Z,Q,h,S,part):
    t,n=Z.shape
    a=SimpleNamespace(Q=Q,h=h)
    H=h@h
    w={'ls':7,'sign':3,'top':10,'all':20}[part]
    scores=np.empty((1+len(S),w))
    for r in range(1+len(S)):
        if r==0:a.Z=Z
        else:
            y=S[r-1,:,None]*Z
            a.Z=y-Q@(Q.T@y)
        a.a=h@a.Z/H
        if part!='sign':a.E=a.Z-np.outer(h,a.a)
        if part=='all':scores[r]=external(a)
        if part=='ls':
            f,s,_=fan_components(a)
            v=t-Q.shape[1]-1
            wy=(v/t)*f-((t-v)/t)*np.sqrt(n/2)
            scores[r]=[*ls_scores(a),f+s,wy]
        if part=='sign':
            q,d=_q(a.Z,h)
            scores[r]=[q,_split_trace(a.Z/np.sqrt(d),Q,h),obes_score(a)]
        if part=='top':scores[r]=xz_sums(a,0,np.random.default_rng(0),10)[0]
    return scores

INITIAL=frozenset(Path(__file__).with_name('top_full_or_initial.txt').read_text().splitlines())

def produce(j,i,part,backend):
    Z,Q,h,S=inputs(j,i)
    if backend=='recorded':
        if part=='ls':
            backend='reference' if len(h)==80 and i<500 else 'fast'
        elif part=='sign':
            backend='reference' if len(h)==80 and i<75 else 'fast'
        elif part=='top':
            lo=i-i%5
            if ('j%03d_i%04d_%04d.npy'%(j,lo,lo+5)) in INITIAL:
                if len(h)==120:
                    from xz_stop import top_scores
                    return top_scores(Z,Q,h,S)
                backend='fast'
            else:
                backend='certificate'
        else:
            backend='reference'
    if backend=='reference':return raw(Z,Q,h,S,part)
    from size_backend import run
    return run(Z,Q,h,S,part,backend)

def target(dest,part,j,lo,hi):
    return dest/part/('j%03d_i%04d_%04d.npy'%(j,lo,hi))

def block(task):
    dest,part,j,lo,hi,backend=task
    file=target(dest,part,j,lo,hi)
    if file.exists():return j,lo,hi,0.
    then=time.monotonic()
    z=np.stack([produce(j,i,part,backend) for i in range(lo,hi)])
    if part=='top' and backend in ('certificate','recorded'):
        for top in z:
            used=np.isfinite(top[:,0]).sum()
            assert np.isfinite(top[:used]).all() and np.isnan(top[used:]).all()
            if used<B+1:assert ((top[1:used]>top[0]).sum(0)>=10).all()
    else:assert np.isfinite(z).all()
    tmp=file.with_suffix('.tmp')
    with tmp.open('wb') as f:np.save(f,z)
    tmp.replace(file)
    return j,lo,hi,time.monotonic()-then

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--part',choices=['ls','sign','top','all'],required=True)
    parser.add_argument('--workers',type=int,default=9)
    parser.add_argument('--backend',default='reference')
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int,default=2000)
    parser.add_argument('--stride',type=int,default=5)
    parser.add_argument('--cache',type=Path,default=Path('runs/boot'))
    parser.add_argument('--T',type=int,choices=[80,120])
    parser.add_argument('--cells',type=int,nargs='+')
    args=parser.parse_args()
    (args.cache/args.part).mkdir(exist_ok=True,parents=True)
    jobs=[]
    for i in range(args.start,args.stop,args.stride):
        h=min(args.stop,i+args.stride)
        for j,c in CELLS.items():
            if args.T and c[0]!=args.T:continue
            if args.cells and j not in args.cells:continue
            if not target(args.cache,args.part,j,i,h).exists():
                jobs.append((args.cache,args.part,j,i,h,args.backend))
    then=time.monotonic()
    done=0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        fs=[pool.submit(block,k) for k in jobs]
        for k,f in enumerate(as_completed(fs),1):
            j,lo,hi,dur=f.result()
            done+=hi-lo
            if k%10==0 or k==len(jobs):print(f'{args.part} {k}/{len(jobs)} {done} panels {time.monotonic()-then:.1f}s, latest {j} {lo}-{hi} {dur:.2f}s',flush=True)
if __name__=='__main__':main()
