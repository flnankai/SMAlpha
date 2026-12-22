"""Re-rank every test on the same monthly restricted-residual sign draws."""
from pathlib import Path
import sys,copy,argparse
import numpy as np
import pandas as pd
from alpha import Panel,ranks,pvalues,FOUR_WEIGHTS
from common_scores import FIXED,LENGTHS,data,cells,spec,cache_path,XCOLS
from report import methods
EXTRA=['SM_L2inf_80_20','CM_Linf']
ORDER=methods[:6]+['PY','FLLM','LS_L246inf','XZ5','AT10','FLY','YYX','LFM','OB_Linf','OB_L2inf']+EXTRA
assert len(ORDER)==18 and set(ORDER)==set(methods+EXTRA)
META=['T','start','end','p','B']
ylab=pd.period_range('2009-07','2024-06',freq='M')
dates=np.array([int(v.strftime('%Y%m')) for v in ylab])
assert len(dates)==180 and FOUR_WEIGHTS==(40,25,25,10)

def benchmark_ranks(raw,tie):
    """Rank ten benchmark tests identically in the application and in null experiments."""
    K=len(raw)
    values={}
    py,s2,s4,s6,mx=raw[:,:5].T
    top=raw[:,5:15]
    fly,wald,q,trace,ob=raw[:,15:].T
    assert (trace>0).all()
    # A certified nonrejection in the null simulation may omit the rest of the
    # ordered sums. They have no role in the scores or ranks of other methods.
    valid=np.isfinite(top[:,0])
    if not valid.all():
        used=int(valid.sum())
        if not (valid[:used].all() and np.isnan(top[used:]).all() and
                np.isfinite(top[:used]).all() and ((top[1:used]>top[0]).sum(0)*20>=K).all()):
            raise ValueError('Insufficient evidence for early nonrejection')
    # Each partial sum uses the same outer signs for centering and scaling.
    if valid.all():
        scale=top[1:].std(0)
        assert scale.min()>0
        at=((top-top[1:].mean(0))/scale).max(1)
    lfm=(q-q[1:].mean())/np.sqrt(2*trace)
    if valid.all():
        z=np.column_stack((py,s2,s4,s6,mx,top[:,4],at,fly,wald,lfm,ob))
        R=ranks(z,tie)
    else:
        keep=[0,1,2,3,4,7,8,9,10]
        z=np.column_stack((py,s2,s4,s6,mx,fly,wald,lfm,ob))
        order=np.lexsort((tie.random((K,11))[:,keep],-z),axis=0)
        R=np.full((K,11),np.nan)
        R[:,keep]=1+np.argsort(order,axis=0)
    cols=['PY','ls2','ls4','ls6','FLLM','XZ5','AT10','FLY','wald','LFM','OB_Linf']
    for k,rank in zip(cols,R[0]):
        if k in ORDER and np.isfinite(rank):values[k]=int(rank)
    # Use the existing benchmark rules on the new marginal midpoint ranks.
    mid=(R-.5)/K
    ls=np.mean(1./np.tan(np.pi*mid[:,1:5]),axis=1)
    yyx=-2*np.log(mid[:,[8,4]]).sum(1)
    tails=mid[:,[9,10]]
    both=.5*np.where(tails<.5,1./np.tan(np.pi*tails),0.).sum(1)
    joints=ranks(np.column_stack((ls,yyx,both)),tie)
    for k,rank in zip(['LS_L246inf','YYX','OB_L2inf'],joints[0]):values[k]=int(rank)
    return values

def rank_panel(x,key):
    """One rank in 1,...,B+1 per method. The first row is the observation."""
    t,u,m=key
    b,seed=spec(key)
    K=b+1
    assert x.shape==(K,8+len(XCOLS)) and np.isfinite(x).all()
    # Recover the random state after generating the common B by T signs.
    r=np.random.default_rng(seed)
    r.choice([-1.,1.],size=(b,t))
    twin=copy.deepcopy(r)
    sm=pvalues(x[0,:4],x[1:,:4],r)
    ratio=pvalues(x[0,:4],x[1:,:4],twin,weights=(80,0,0,20))[-1]
    cm=pvalues(x[0,4:8],x[1:,4:8],twin)[3]
    values={k:int(np.rint(K*v)) for k,v in zip(methods[:6]+EXTRA,[*sm,ratio,cm])}
    raw=x[:,8:]
    values.update(benchmark_ranks(raw,np.random.default_rng([834533,t,u,m])))
    assert set(values)==set(ORDER) and min(values.values())>=1 and max(values.values())<=K
    return [t,dates[u],dates[u+t-1],m,b]+[values[k] for k in ORDER]

def read_cache(folder,subset=None):
    keys=cells() if subset is None else subset
    rows=[rank_panel(np.load(cache_path(folder,key)),key) for key in keys]
    return pd.DataFrame(rows,columns=META+ORDER)

def nominal(r):
    out=r[META].copy()
    out[ORDER]=r[ORDER].div(r.B+1,axis=0)
    return out

def summarize(ranks_table,folder=Path('.')):
    """The nominal five-percent decision is made before rounding."""
    r=ranks_table
    assert len(r)==1054 and not r.duplicated(META[:-1]).any()
    assert (r[ORDER].min(axis=1)>=1).all() and (r[ORDER].max(axis=1)<=r.B+1).all()
    allp=nominal(r)
    cols=['T','start','end','p','B']+ORDER
    allp.to_csv(folder/'window_pvalues.csv',index=False,float_format='%.4f')
    fixed=pd.concat([allp[(allp['T']==t)&(allp.start==dates[u])] for t,u in FIXED],ignore_index=True)
    assert len(fixed)==8
    fixed.to_csv(folder/'empirical.csv',index=False,float_format='%.4f')
    wide=fixed[ORDER].T.copy()
    wide.columns=['%d-%d_F%d'%(a,b,c) for a,b,c in zip(fixed.start,fixed.end,fixed.p)]
    wide=wide.loc[:,['200907-202406_F3','200907-202406_F5']]
    wide.to_csv(folder/'Empirical_pvalues_v50.csv',index_label='method',float_format='%.4f')
    stats=[]
    for t in LENGTHS:
        for m in (3,5):
            sub=r[(r['T']==t)&(r.p==m)].sort_values('start')
            assert len(sub)==181-t and np.array_equal(sub.start,dates[:181-t]) and np.array_equal(sub.end,dates[t-1:])
            indicators=(20*sub[ORDER]).le(sub.B+1,axis=0)
            counts=indicators.sum(0)
            for k in ORDER:
                stats.append([t,m,k,len(sub),int(counts[k]),100*counts[k]/len(sub),
                         int(1+(counts[methods]>counts[k]).sum()) if k in methods else None])
    out=pd.DataFrame(stats,columns=['months','factors','method','windows','rejections','rate_percent','rank_main'])
    out['rank_main']=out.rank_main.astype('Int64')
    out.to_csv(folder/'Rolling_rejections_v50.csv',index=False,float_format='%.9f')
    print('Full panel and three fixed windows')
    print(wide.to_string())
    print('Rejection rates, percent')
    print(out.pivot(index='method',columns=['months','factors'],values='rate_percent').loc[ORDER].round(2).to_string())
    return fixed,out

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,help='Recalculate ranks from the arrays produced by common_scores.py')
    opts=ap.parse_args()
    if opts.cache:
        r=read_cache(opts.cache)
        r.to_csv('window_ranks.csv',index=False)
    else:
        r=pd.read_csv('window_ranks.csv')
    summarize(r)
