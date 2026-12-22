"""Reconstruct the spatial tests and their size-corrected power estimates from the supplied ranks."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from evaluate import base,tabulate,sc,keys,cols
from alpha import FOUR_WEIGHTS,Panel,refit_test
from simulate import make_sample,B

def equal(a,b):
    pd.testing.assert_frame_equal(a.reset_index(drop=True),b.reset_index(drop=True),
                                  check_dtype=False,check_exact=False,atol=1.e-10,rtol=1.e-10)
def check(src,spot):
    win='four'
    assert FOUR_WEIGHTS==(40,25,25,10)
    off,m,r=dict(check=(280000,1000,300),primary=(0,2000,1000))[src]
    with np.load(src+'_ranks.npz') as arr:
        assert len(arr.files)==324
        summary,powers,sizes,cuts=tabulate(src,arr,cols,save=False)
        equal(powers,pd.read_csv(src+'_powers.csv'))
        equal(sizes,pd.read_csv(src+'_sizes.csv'))
        equal(cuts,pd.read_csv(src+'_cutoffs.csv'))
        equal(summary.rename_axis('method').reset_index(),pd.read_csv(src+'_summary.csv'))
        if src=='primary':
            with np.load('main_scores.npz') as scores:
                for k in arr.files:
                    np.testing.assert_array_equal(scores[k][:,:6],arr[k][:,[0,1,2,3,4,cols.index(win)]]/200.)
            for df,f in [(powers,'power_corrected.csv'),(sizes,'size.csv')]:
                ans=pd.read_csv(f)
                a=df.set_index(keys).sort_index()
                b=ans.set_index(keys).sort_index()
                assert a.index.equals(b.index)
                np.testing.assert_allclose(a[base+[win]],b[['SM_L2','SM_L4','SM_L6','SM_Linf','SM_L2inf','SM_L246inf']],atol=1.e-10)
        for j,par in enumerate(sc):
            a=arr['cell%02d'%j]
            assert (a.min()>=1 and a.max()<=B+1 and a.shape==(r if par[4] else m,len(cols)))
            if not spot or j%13!=0:continue
            i=(17+j)%len(a)
            w=FOUR_WEIGHTS
            for setting,ix in [(w,cols.index(win)),((w[0],0,0,w[3]),-1)]:
                F,Y,rng=make_sample(par,j,i+off)
                signs=rng.choice([-1.,1.],size=(B,len(Y)))
                y=refit_test(Panel(Y,F),signs,rng,weights=setting)
                np.testing.assert_array_equal(a[i,[0,1,2,3,4,ix]]/200.,y)
        print(src,24*m+300*r,'panels. All powers, raw sizes and null boundaries verified.')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--spot',action='store_true',help='also refit selected panels from their original seeds')
    parser.add_argument('blocks',nargs='*')
    args=parser.parse_args()
    for tag in args.blocks or ['primary','check']:check(tag,args.spot)
