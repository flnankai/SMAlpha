"""Pointwise comparisons of one fixed four-norm test with all benchmarks.

The 0.05 tolerance is an absolute difference in rejection probabilities, a
descriptive threshold, not an equivalence test or confidence bound.
"""
from pathlib import Path
import pandas as pd
from report import methods

def compare(root):
    data=pd.read_csv(root/'power_corrected.csv')
    keep=['T','N','p','dep','law','s']
    d=data[keep+['SM_L246inf','LFM','XZ5','OB_L2inf','SM_L2','SM_L2inf']].copy()
    for suffix,m in [('all',methods[6:]),('without_LFM',[name for name in methods[6:] if name!='LFM'])]:
        assert len(m)==(10 if suffix=='all' else 9)
        d['leader_'+suffix]=data[m].idxmax(axis=1)
        d['best_'+suffix]=data[m].max(axis=1)
        g=d.SM_L246inf-d['best_'+suffix]
        d['gap_'+suffix]=g
        d['leading_or_tied_'+suffix]=(g>=-1.e-12).astype(int)
        d['within_5pp_or_ahead_'+suffix]=(g>=-.05-1.e-12).astype(int)
    assert len(d)==300
    d.to_csv(root/'benchmark_gaps.csv',index=False,float_format='%.12g')
    for (t,nf,dep,law),a in d.groupby(['T','p','dep','law'],sort=False):
        print(t,nf,dep,law,len(a),[(a['leading_or_tied_'+v].sum().item(),
              a['within_5pp_or_ahead_'+v].sum().item(),round(a['gap_'+v].min(),3))
               for v in ['all','without_LFM']])

if __name__=='__main__':
    compare(Path('.'))
