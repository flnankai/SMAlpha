"""Prepare original null rejection rates and size-corrected power, separately."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.special import ndtr,gammaincc
from simulate import scenarios,energy,core_names
from obes import with_adaptive
from calibrate import critical,rejection
methods=core_names[:6]+['PY','LS_L246inf','OB_Linf','FLLM','XZ5','AT10','FLY','YYX','LFM','OB_L2inf']
def load_panel(j,part):
    return np.load('runs/'+part+'/%02d.npy'%j)
def collect(count=324):
    d={}
    for j in range(count):
        core=load_panel(j,'core')
        # The six proposed tests and Feng et al. use their own p-values.
        core=core[:,[0,1,2,3,4,5,core_names.index('FLLM')]]
        # Additional benchmark inputs are independent of the pilot.
        pe=load_panel(j,'power')
        arr=np.column_stack([core[:,:6],load_panel(j,'original'),core[:,6],load_panel(j,'xz'),
                             pe[:,:2],load_panel(j,'lfm')])
        arr=with_adaptive(arr)
        assert arr.shape==(list(scenarios())[j][-1],len(methods))
        assert np.isfinite(arr).all()
        d['cell%02d'%j]=arr
    if count==len(list(scenarios())):
        np.savez_compressed('main_scores.npz',**d)
    return d
def reported_p(z):
    # All other entries already are p-values. Use monotone scores for
    # ranking FLY and YYX to avoid underflow of very small p-values.
    p=z.copy()
    a,b=methods.index('FLY'),methods.index('YYX')
    p[:,a]=ndtr(z[:,a])
    p[:,b]=gammaincc(2.,-z[:,b])
    assert p.min()>=0 and p.max()<=1
    return p
def tabulate(d,save=True,scenarios=scenarios,energy=energy,directory=Path('.')):
    raw=[];powers=[];thresholds=[];bounds={}
    for j,par in enumerate(scenarios()):
        t,n,law,dep,s,nf,r=par
        code='cell%02d'%j
        if code not in d: continue
        z=d[code]
        assert z.shape==(r,len(methods)) and np.isfinite(z).all()
        if s==0:
            pv=reported_p(z)
            raw.append([*par,*(pv<=.05).mean(0)])
            c,rho=critical(z)
            bounds[(t,n,law,dep,nf)]=(c,rho)
            assert np.allclose(rejection(z,c,rho).sum(0),r*.05)
            for col,method in enumerate(methods):
                thresholds.append([t,n,law,dep,nf,method,c[col],rho[col],(z[:,col]<c[col]).sum(),
                                   (z[:,col]==c[col]).sum(),r])
        else:
            c,rho=bounds[(t,n,law,dep,nf)]
            p=rejection(z,c,rho)
            powers.append([*par,energy(t,law),*p.mean(0)])
    cols=['T','N','law','dep','s','p','rep']
    R=pd.DataFrame(raw,columns=cols+methods)
    P=pd.DataFrame(powers,columns=cols+['energy']+methods)
    C=pd.DataFrame(thresholds,columns=['T','N','law','dep','p','method','boundary','tie_probability','below','equal','rep'])
    if save:
        assert len(R)==24 and len(P)==300 and len(C)==24*len(methods)
        R.to_csv(directory/'size.csv',index=False,float_format='%.8g')
        P.to_csv(directory/'power_corrected.csv',index=False,float_format='%.12g')
        C.to_csv(directory/'critical.csv',index=False,float_format='%.17g')
    return R,P,C
if __name__=='__main__':
    if '--collect' in sys.argv: collect()
    with np.load('main_scores.npz') as d:
        R,P,C=tabulate(d)
    print('Original empirical size, percent')
    print((R[methods].T*100).round(2).to_string())
    print('Size-corrected L2 power on the dense alternative')
    print(P[P.s==P.N][['T','N','dep','law','p','energy','SM_L2']])

