"""Joint recalculation and paired size comparison in the 24 original null designs."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
from pathlib import Path
import numpy as np
import pandas as pd
import argparse
from scipy.stats import binom
from bootstrap_size import target,CELLS,B
from empirical import ORDER,benchmark_ranks
from report import reported_p,methods
HERE=Path(__file__).resolve().parent
EXT=ORDER[6:16]
NAMES=ORDER[:16]
assert B==199
def join(ls,top,sign):
    return np.column_stack((ls[:,:5],top,ls[:,5:],sign))
def decision_one(raw,j,i):
    d=benchmark_ranks(raw,np.random.default_rng([834533,7121,j,i]))
    used=int(np.isfinite(raw[:,5]).sum())
    if used<B+1:
        assert 'XZ5' not in d and 'AT10' not in d
        assert np.all((raw[1:used,5:15]>raw[0,5:15]).sum(0)>=10)
    else:assert set(EXT)==set(d)
    decisions=[(20*d[k]<=B+1) if k in d else False for k in EXT]
    return [*decisions,used]
def collect(cache,stop):
    assert stop==2000
    saved={}
    for j in CELLS:
        output=[]
        for lo in range(0,stop,5):
            hi=lo+5
            arrays=[np.load(target(cache,part,j,lo,hi)) for part in ['ls','top','sign']]
            assert all(len(a)==5 for a in arrays)
            for ix,(ls,top,sign) in enumerate(zip(*arrays)):
                z=join(ls,top,sign)
                assert z.shape==(B+1,20) and np.isfinite(z[:,[0,1,2,3,4,15,16,17,18,19]]).all()
                output.append(decision_one(z,j,lo+ix))
        a=np.array(output,dtype='uint8')
        assert a.shape==(stop,len(EXT)+1) and a[:,:10].max()<=1 and a[:,10].min()>=11 and a[:,10].max()<=B+1
        saved['cell%02d'%j]=a
    np.savez_compressed(HERE/'common_null_decisions.npz',**saved)

def summaries(folder=HERE):
    old=np.load(folder/'main_scores.npz')
    saved=np.load(folder/'common_null_decisions.npz')
    r_set=set()
    rows=[]
    for j,(t,n,law,dep,s,m,total) in CELLS.items():
        key='cell%02d'%j
        r=saved[key]
        nr=len(r)
        assert nr==total==len(old[key])==2000
        assert r.shape==(nr,11) and np.all(r[:,:10]<=1) and np.all((r[:,10]>=11)&(r[:,10]<=B+1))
        assert np.all(r[r[:,10]<B+1,3:5]==0)
        r_set.add(nr)
        original=reported_p(old[key])
        orig=pd.DataFrame(original,columns=methods)[NAMES].values<=.05
        boot=np.column_stack((orig[:,:6],r[:,:10].astype(bool)))
        for k,x,y in zip(NAMES,orig.T,boot.T):
            rows.append([j,t,n,m,dep,law,k,nr,B,int(x.sum()),int(y.sum()),int((x&~y).sum()),
                         int((~x&y).sum()),100*x.mean(),100*y.mean(),100*(y.mean()-x.mean())])
    assert len(r_set)==1
    nr=r_set.pop()
    assert nr==2000
    df=pd.DataFrame(rows,columns=['cell','T','N','factors','dep','law','method','replications','sign_draws',
        'published_rejections','bootstrap_rejections','published_only','bootstrap_only',
        'published_pct','bootstrap_pct','change_pp'])
    assert len(df)==384
    assert ((df.bootstrap_rejections-df.published_rejections)==(df.bootstrap_only-df.published_only)).all()
    table1=pd.read_csv(folder/'size.csv').set_index(['T','N','p','dep','law'])
    assert len(table1)==24 and (table1.rep==2000).all()
    for row in df.itertuples():
        val=table1.loc[(row.T,row.N,row.factors,row.dep,row.law),row.method]
        assert abs(2000*val-row.published_rejections)<1e-7
    df.to_csv(folder/'Size_comparison_v50.csv',index=False,float_format='%.6f')
    pooled=[]
    for k in NAMES:
        sub=df[df.method==k]
        w=sub.published_pct
        v=sub.bootstrap_pct
        lo,hi=binom.ppf([.025,.975],nr,.05)
        pooled.append([k,nr*len(sub),w.mean(),v.mean(),w.min(),w.max(),v.min(),v.max(),
                       (w-5).abs().mean(),(v-5).abs().mean(),int(sub.bootstrap_rejections.between(lo,hi).sum()),
                       int(sub.published_only.sum()),int(sub.bootstrap_only.sum())])
    p=pd.DataFrame(pooled,columns=['method','total','original_pct','bootstrap_pct','original_min','original_max',
         'bootstrap_min','bootstrap_max','original_abs_gap','bootstrap_abs_gap','within_binomial_band','published_only','bootstrap_only'])
    print(p.round(3).to_string(index=False))
    p.to_csv(folder/'size_summary.csv',index=False,float_format='%.8f')
    return df,p
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,help='Rebuild decisions from raw panel scores')
    ap.add_argument('--replications',type=int,default=2000)
    opt=ap.parse_args()
    if opt.cache:collect(opt.cache,opt.replications)
    summaries()
