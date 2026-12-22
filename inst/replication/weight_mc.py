"""Paired Monte Carlo uncertainty for fixed weight comparisons at a matched 5% size."""
from pathlib import Path
import numpy as np
import pandas as pd
from evaluate import bands,base,cols
from simulate import scenarios
from calibrate import critical,rejection

BANDS=['sparse','inter','middle','dense','full','all']
def weight_mc(src, reps=1000):
    use=['two','four','endpoints_ratio']
    pos=[cols.index(k) for k in use]
    differences=[(1,0),(1,2)]
    name=['two','endpoints_ratio']
    if src=='primary':
        comparisons=np.load('main_scores.npz')
        name+=['OB_L2inf']
        differences.append((1,3))
        use+=['OB_L2inf']
    panel_keys=['T','N','law','dep','s','p']
    rng=np.random.default_rng(540184 if src=='primary' else 639841)
    df=pd.read_csv(src+'_powers.csv')
    sc=list(scenarios())
    ids={par[:6]:'cell%02d'%j for j,par in enumerate(sc)}
    boot=np.zeros((reps,len(df),len(use)))
    values=np.zeros((len(df),len(use)))
    with np.load(src+'_ranks.npz') as ranks:
        def read(code):
            x=ranks[code][:,pos]/200.
            if src=='primary':
                v=comparisons[code]
                np.testing.assert_allclose(x[:,[0,1]],v[:,[4,5]],atol=1.e-14)
                x=np.column_stack((x,v[:,-1]))
            return x
        for (t,n,l,d,p),a in df.groupby(['T','N','law','dep','p'],sort=True):
            z0=read(ids[t,n,l,d,0,p])
            alts=[read(ids[t,n,l,d,s,p]) for s in a.s]
            m=len(z0);r=len(alts[0]);k=m//20
            c,rho=critical(z0)
            v=np.array([rejection(x,c,rho).mean(0) for x in alts])
            np.testing.assert_allclose(v[:,:3],a[use[:3]],atol=1.e-11)
            values[a.index]=v
            for begin in range(0,reps,25):
                b=min(25,reps-begin)
                z=z0[rng.integers(0,m,(b,m),dtype=np.int32)]
                q=np.partition(z,k-1,axis=1)[:,k-1:k]
                f=(k-(z<q).sum(1))/(z==q).sum(1)
                for i,alt in zip(a.index,alts):
                    w=alt[rng.integers(0,r,(b,r),dtype=np.int32)]
                    boot[begin:begin+b,i]=((w<q).sum(1)+f*(w==q).sum(1))/r
    out=[]
    for law in ['All','Heavy','N','t3','Mix']:
        mask0=(df.law!='N') if law=='Heavy' else ((df.s>0) if law=='All' else df.law==law)
        for tag,ind in bands(df).items():
            mask=mask0&ind
            s=values[mask]
            avg=boot[:,mask,:].mean(1)
            for target,(i,j) in zip(name,differences):
                delta=s[:,i]-s[:,j]
                bd=avg[:,i]-avg[:,j]
                out.append([src,law,tag,target,len(s),s[:,i].mean(),s[:,j].mean(),delta.mean(),
                            bd.std(ddof=1),int((delta>1.e-12).sum()),int((abs(delta)<=1.e-12).sum()),
                            delta.min(),delta.max()])
    pd.DataFrame(out,columns=['sample','law','band','benchmark','cells','power_selected',
       'power_benchmark','difference','paired_mcse','wins','ties','minimum','maximum']).to_csv(
         src+'_paired.csv',index=False,float_format='%.12g')
if __name__=='__main__':
    import sys
    for tag in sys.argv[1:] or ['primary','check']:weight_mc(tag)
