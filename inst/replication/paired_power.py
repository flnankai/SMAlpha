"""Paired Monte Carlo uncertainty for the spatial tests and their closest benchmarks.

The same row indices resample every method for each null panel and
each alternative panel. Critical values and tie fractions are estimated
anew inside every resample. The support grid shares the null draws in
each design. The estimates concern Monte Carlo error, not sampling
uncertainty about any population of designs.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from report import methods
from simulate import scenarios
from calibrate import critical,rejection
from scipy.stats import spearmanr

tests = ['SM_L2','LFM','SM_L2inf','SM_L246inf','OB_L2inf']
pairs = [(1,0),(0,2),(2,3),(0,3),(1,3),(3,4),(2,4)]
labels = ['LFM_minus_L2','L2_minus_L2inf','L2inf_minus_four','L2_minus_four',
          'LFM_minus_four','four_minus_OB','L2inf_minus_OB']
i1,i2=np.array(pairs).T
key=['T','N','p','dep','law']
def resample(z0,alts,rng,b=1000):
    # Replication counts maintained separately at the null and alternative.
    m,p=z0.shape
    K=m//20
    n=alts[0].shape[0]
    out=np.empty((b,len(alts),p))
    for a in range(0,b,25):
        k=min(b-a,25)
        z=z0[rng.integers(0,m,(k,m),dtype=np.int32)]
        c=np.partition(z,K-1,axis=1)[:,K-1:K]
        r=(K-(z<c).sum(1))/(z==c).sum(1)
        for i,alt in enumerate(alts):
            x=alt[rng.integers(0,n,(k,n),dtype=np.int32)]
            out[a:a+k,i]=((x<c).sum(1)+r*(x==c).sum(1))/n
    return out[:,:,i1]-out[:,:,i2]

def summarize(root=Path('.'),b=1000):
    df=pd.read_csv(root/'power_corrected.csv')
    ids={par[:6]:j for j,par in enumerate(scenarios())}
    cols=[methods.index(t) for t in tests]
    rows=[]
    collected=[]
    with np.load(root/'main_scores.npz') as f:
        for (t,n,p,d,l),sub in df.groupby(key,sort=True):
            supports=sorted(map(int,sub.s))
            codes=[ids[t,n,l,d,s,p] for s in [0]+supports]
            null,*alts=[f['cell%02d'%j][:,cols] for j in codes]
            c,rho=critical(null)
            r=np.array([rejection(x,c,rho) for x in alts])
            pw=r.mean(1)
            np.testing.assert_allclose(pw,sub.sort_values('s')[tests].values,atol=1.e-11,rtol=0)
            gap=pw[:,i1]-pw[:,i2]
            np.testing.assert_allclose(gap[:,4],gap[:,0]+gap[:,1]+gap[:,2],atol=1.e-13)
            sim=resample(null,alts,np.random.default_rng([93271,codes[0]]),b)
            for j,s in enumerate(supports):
                mcse=sim[:,j].std(0,ddof=1)
                corr=spearmanr(alts[j][:,0],alts[j][:,1]).statistic
                rows.append([t,n,p,d,l,s,*pw[j],*gap[j],*mcse,corr])
            assert supports[-1]==n
            collected.append(((t,n,p,d,l),pw[-1],gap[-1],sim[:,-1]))
    fields=key+['s']+tests+labels+['mcse_'+k for k in labels]+['rank_correlation_LFM_L2']
    det=pd.DataFrame(rows,columns=fields)
    det.to_csv(root/'paired_power.csv',index=False,float_format='%.12g')
    results=[]
    for d0 in ['AR','SAR','Pooled']:
        for law in ['N','t3','Mix','Heavy']:
            x=[r for r in collected if (d0=='Pooled' or d0==r[0][3]) and
               (r[0][4]==law or (law=='Heavy' and r[0][4] in ['t3','Mix']))]
            means=np.mean([r[1] for r in x],axis=0)
            diff=np.mean([r[2] for r in x],axis=0)
            se=np.mean([r[3] for r in x],axis=0).std(0,ddof=1)
            results.append([d0,law,len(x),*means,*diff,*se])
    res=pd.DataFrame(results,columns=['dep','law','cells']+tests+labels+['mcse_'+k for k in labels])
    res.to_csv(root/'dense_power.csv',index=False,float_format='%.12g')
    print(res.round(4).to_string(index=False))
if __name__=='__main__': summarize()
