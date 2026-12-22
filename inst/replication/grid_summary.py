"""Descriptive grid averages and paired Monte Carlo sensitivity for the XZ(5) contrast.

Each support size gets equal weight in a given (T,N,error law,correlation)
setting. The primary results are the individual size-corrected power curves.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from simulate import scenarios
from report import methods
from calibrate import critical,rejection

def paired(a0,alts,seed,B=1000):
    """Resample whole panels, pairing the two methods in every draw.
    Refit the two size corrections once per bootstrap draw from the resampled
    nulls. Then resample each alternative separately, using the same two
    critical values across its support grid. Return MC standard errors.
    """
    m=len(a0)
    rng=np.random.default_rng(seed)
    diffs=np.empty((B,len(alts)))
    for k in range(0,B,50):
        b=min(50,B-k)
        x=a0[rng.integers(0,m,(b,m),dtype=np.int32)]
        cut=np.partition(x,m//20-1,axis=1)[:,m//20-1:m//20]
        rho=(m//20-(x<cut).sum(1))/(x==cut).sum(1)
        for j,alt in enumerate(alts):
            n=len(alt)
            y=alt[rng.integers(0,n,(b,n),dtype=np.int32)]
            frac=((y<cut).sum(1)+rho*(y==cut).sum(1))/n
            diffs[k:k+b,j]=frac[:,0]-frac[:,1]
    return diffs.std(axis=0,ddof=1),diffs.mean(1).std(ddof=1)

def main():
    rows=[]
    out=[]
    cols=['T','N','p','dep','law']
    power=pd.read_csv('power_corrected.csv')
    ids={v[:6]:'cell%02d'%j for j,v in enumerate(scenarios())}
    indices=[methods.index(label) for label in ['SM_L246inf','XZ5']]
    with np.load('main_scores.npz') as scores:
        for (t,n,nf,d,l),frame in power.groupby(cols,sort=False):
            a=frame.sort_values('s')
            seq=[ids[t,n,l,d,s,nf] for s in [0]+a.s.tolist()]
            z0,*zs=[scores[m][:,indices] for m in seq]
            c,r=critical(z0)
            stat=np.array([rejection(z,c,r).mean(0) for z in zs])
            np.testing.assert_allclose(stat,a[['SM_L246inf','XZ5']].values,rtol=0,atol=1.e-12)
            diff=stat[:,0]-stat[:,1]
            se,avgse=paired(z0,zs,[772129,int(seq[0][4:])])
            rows.append([t,n,nf,d,l,len(a),*a[methods].mean().tolist(),diff.mean(),avgse,
                         (diff>0).sum(),(diff==0).sum(),(diff<0).sum()])
            for i,s in enumerate(a.s):
                out.append([t,n,nf,d,l,s,*stat[i],diff[i],se[i]])
    result=pd.DataFrame(rows,columns=cols+['grid_size']+methods+['SM_minus_XZ5',
        'paired_mcse','SM_higher','ties','XZ5_higher'])
    details=pd.DataFrame(out,columns=cols+['s','SM_L246inf','XZ5','SM_minus_XZ5','paired_mcse'])
    assert len(result)==24 and len(details)==300
    result.to_csv('grid_means.csv',index=False,float_format='%.10g')
    details.to_csv('paired_XZ5.csv',index=False,float_format='%.10g')
    print(result[cols+['SM_L246inf','XZ5','SM_minus_XZ5','paired_mcse']].round(4).to_string(index=False))

if __name__=='__main__':
    main()
