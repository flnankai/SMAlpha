"""Reproduce ancillary comparisons in Section 6, without changing any table."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.special import log_ndtr
from common_scores import data, Panel, fan_components, FIXED
root=Path(__file__).resolve().parent

def details(folder):
    Y,F=data(folder)
    scores=pd.read_csv(root/'window_pvalues.csv')
    out=[]
    for t,u in FIXED:
        for f in (3,5):
            panel=Panel(Y.values[u:u+t],F.values[u:u+t,:f])
            w,s,c=fan_components(panel)
            d=scores[(scores['T']==t)&(scores.start==Y.index[u])&(scores.p==f)].iloc[0]
            out.append([Y.index[u],Y.index[u+t-1],f,w,s,c,log_ndtr(-w-s),d.FLY])
    fly=pd.DataFrame(out,columns=['start','end','p','wald','screen','C','log_original_p','sign_bootstrap_p'])
    assert (fly.log_original_p < np.log(.05)).all() and (fly.sign_bootstrap_p[2:]>.05).all()
    fly.to_csv(root/'FLY_calibration.csv',index=False,float_format='%.15g')
    stats=[]
    for (t,f),g in scores.loc[scores['T']<180].groupby(['T','p']):
        j=g.SM_L246inf<=.05
        h=g.SM_L2inf<=.05
        stats.append([t,f,len(g),int((j&h).sum()),int((j&~h).sum()),int((~j&h).sum()),
                      int((~j&~h).sum()),int(g.SM_L246inf.between(.045,.055).sum()),
                      int((g.XZ5.le(.05)&g.end.between(202001,202212)).sum())])
    a=pd.DataFrame(stats,columns=['T','p','windows','both','four_only','two_only','neither',
        'four_p_045_to_055','XZ5_rejections_ending_2020_to_2022'])
    a.to_csv(root/'rolling_combinations.csv',index=False)
    print(a.to_string(index=False))
    print('Fixed FLY normal decisions and common sign-bootstrap decisions verified.')
if __name__=='__main__':
    details(sys.argv[1] if len(sys.argv)>1 else root/'data')
