"""Independent audit of the sign-calibration experiment, including the stopping rule."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from pathlib import Path
import argparse
import pandas as pd
from bootstrap_size import CELLS,inputs,raw,target
from empirical import ORDER
from report import methods,reported_p
from size_summary import join,decision_one
ROOT=Path(__file__).resolve().parent

def ranks(z,gen):
    o=np.lexsort((gen.random(z.shape),-z),axis=0)
    r=np.zeros_like(o)
    np.put_along_axis(r,o,np.arange(1,len(o)+1)[:,None],axis=0)
    return r

def verification(a,j,i):
    """Independent recalculation for fully evaluated draws."""
    assert a.shape==(200,20) and np.isfinite(a).all()
    top=a[:,5:15]
    adaptive=((top-top[1:].mean(0))/top[1:].std(0)).max(axis=1)
    lfm=(a[:,17]-a[1:,17].mean())/np.sqrt(2*a[:,18])
    z=np.column_stack((a[:,:5],a[:,9],adaptive,a[:,15],a[:,16],lfm,a[:,19]))
    rng=np.random.default_rng([834533,7121,j,i])
    r=ranks(z,rng)
    u=(r-.5)/200
    ls=(1/np.tan(np.pi*u[:,1:5])).mean(axis=1)
    yyx=-2*(np.log(u[:,8])+np.log(u[:,4]))
    ob=np.maximum(1/np.tan(np.pi*u[:,9:11]),0).mean(axis=1)
    joint=ranks(np.column_stack([ls,yyx,ob]),rng)[0]
    tests=[r[0,0],r[0,4],joint[0],r[0,5],r[0,6],r[0,7],joint[1],r[0,9],r[0,10],joint[2]]
    return np.array(tests)<=10

def reference(cache):
    # Compare full scores including all 199 signs against the original routines
    # for each of the 24 designs. Check matched panel generation independently.
    nstops=0
    old=np.load(ROOT/'main_scores.npz')
    for j,c in CELLS.items():
        for i in (0,500,1999):
            args=inputs(j,i)
            src=raw(*args,'all')
            direct=verification(src,j,i)
            ls,top,sign=[np.load(target(cache,k,j,i-i%5,i-i%5+5))[i%5] for k in ('ls','top','sign')]
            vals=join(ls,top,sign)
            used=np.isfinite(top[:,0]).sum()
            np.testing.assert_allclose(vals[:,[0,1,2,3,4,15,16,17,18,19]],src[:,[0,1,2,3,4,15,16,17,18,19]],rtol=2e-9,atol=5e-9)
            np.testing.assert_allclose(vals[:used,5:15],src[:used,5:15],rtol=2e-5,atol=1e-5)
            np.testing.assert_array_equal(direct,decision_one(vals,j,i)[:10])
            if used<200:
                nstops+=1
                assert np.all((top[1:used]>top[0]).sum(0)>=10) and not np.any(direct[3:5])
            # The fitted Wald-plus-screening score is independently archived.
            np.testing.assert_allclose(src[0,15],-old['cell%02d'%j][i,methods.index('FLY')],atol=1e-9)
            print('Checked',j,'rows',used,'of 200',flush=True)
    print('72 complete panels match with',nstops,'certified nonrejections.')

def validate():
    z=np.load(ROOT/'common_null_decisions.npz')
    old=np.load(ROOT/'main_scores.npz')
    summary=pd.read_csv(ROOT/'Size_comparison_v50.csv')
    mean=pd.read_csv(ROOT/'size_summary.csv')
    assert len(summary)==384 and len(mean)==16
    for j,c in CELLS.items():
        name='cell%02d'%j
        b=z[name]
        n=len(b)
        assert n==len(old[name])==2000
        p=reported_p(old[name])
        for i,method in enumerate(ORDER[:16]):
            row=summary.loc[(summary.cell==j)&(summary.method==method)].iloc[0]
            v=p[:,methods.index(method)]<=.05
            w=v if i<6 else b[:,i-6].astype(bool)
            assert (row['T'],row.N,row.law,row.dep,row.factors)==(c[0],c[1],c[2],c[3],c[5])
            assert row.replications==n and row.sign_draws==199
            assert row.published_rejections==v.sum() and row.bootstrap_rejections==w.sum()
            assert row.published_only==(v&~w).sum() and row.bootstrap_only==(w&~v).sum()
            assert abs(row.published_pct-100*v.mean())<1e-6 and abs(row.bootstrap_pct-100*w.mean())<1e-6
    for k in ORDER[:16]:
        s=summary[summary.method==k]
        row=mean[mean.method==k].iloc[0]
        assert len(s)==24 and row.total==s.replications.sum()
        np.testing.assert_allclose([row.original_pct,row.bootstrap_pct,row.bootstrap_min,row.bootstrap_max],
             [100*s.published_rejections.sum()/row.total,100*s.bootstrap_rejections.sum()/row.total,s.bootstrap_pct.min(),s.bootstrap_pct.max()],atol=1e-7)
    print('Verified the 24 designs, all paired decisions and both size summaries.')
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--reference',type=Path,help='Re-evaluate three full samples and all 199 signs per cell using the reference implementation.')
    opt=a.parse_args()
    if opt.reference:reference(opt.reference)
    else:validate()
