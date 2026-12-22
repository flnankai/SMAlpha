"""Compare 80, 90, 100 and 110 months using all end dates and a shared calendar."""
from pathlib import Path
import pandas as pd
import numpy as np
from empirical import ORDER, META, methods
from common_scores import FOCUS

def compare(root):
    r=pd.read_csv(root/'window_ranks.csv')
    r=r[r['T'].isin(FOCUS)].reset_index(drop=True)
    assert (r.B==1999).all() and len(r)==688
    p=pd.read_csv(root/'window_pvalues.csv')
    p=p[p['T'].isin(FOCUS)].reset_index(drop=True)
    pd.testing.assert_frame_equal(p[META],r[META])
    np.testing.assert_array_equal(p[ORDER].values,r[ORDER].values/2000)
    ends=set.intersection(*[set(x.end) for _,x in r.groupby(['T','p'])])
    assert sorted(ends)==list(pd.period_range('2018-08','2024-06',freq='M').strftime('%Y%m').astype(int))
    p['common_end']=p.end.isin(ends).astype(int)
    p.to_csv(root/'Rolling_pvalues_v50.csv',index=False,float_format='%.4f')
    reference=pd.read_csv(root/'Rolling_rejections_v50.csv').set_index(['months','factors','method'])
    long=[]
    pairs=[]
    wide=[]
    for scope,sub in [('All',r),('Matched',r[r.end.isin(ends)])]:
        full=pd.DataFrame({'sample':scope,'method':ORDER})
        for (t,m),x in sub.groupby(['T','p']):
            n=len(x)
            assert n==(181-t if scope=='All' else 71)
            assert x.end.is_unique
            hits=(20*x[ORDER].values<=x.B.values[:,None]+1)
            count=pd.Series(hits.sum(0),index=ORDER)
            ranking=count.loc[methods].rank(ascending=False,method='min')
            label='%d_F%d'%(t,m)
            full[label+'_pct']=100*count.values/n
            full[label+'_rejections']=count.values
            base=hits[:,ORDER.index('SM_L246inf')]
            for j,k in enumerate(ORDER):
                z=count[k]
                rk=ranking.get(k,None)
                if scope=='All':
                    key=reference.loc[(t,m,k)]
                    assert key.windows==n and key.rejections==z
                    assert abs(key.rate_percent-100*z/n)<1e-8
                    assert (k in methods and int(rk)==key.rank_main) or (k not in methods and pd.isna(key.rank_main))
                long.append([scope,t,m,k,n,z,100*z/n,rk])
                other=hits[:,j]
                pairs.append([scope,t,m,k,n,int(np.sum(base&other)),int(np.sum(base&~other)),
                     int(np.sum(~base&other)),int(np.sum(~base&~other)),100*(base.sum()-z)/n])
        wide.append(full[['sample','method']+[f'{t}_F{m}_{typ}' for typ in ('pct','rejections') for m in (3,5) for t in FOCUS]])
    out=pd.DataFrame(long,columns=['sample','months','factors','method','windows','rejections','rate_percent','rank_main'])
    out['rank_main']=out.rank_main.astype('Int64')
    out.to_csv(root/'comparison_long.csv',index=False,float_format='%.9f')
    wide=pd.concat(wide)
    wide.to_csv(root/'Window_comparison_v50.csv',index=False,float_format='%.4f')
    pd.DataFrame(pairs,columns=['sample','months','factors','comparison','windows','both','four_only',
                 'comparison_only','neither','four_minus_comparison_pp']).to_csv(root/'paired_windows.csv',index=False,float_format='%.6f')
    for scope,data in out.groupby('sample'):
        print(scope)
        print(data.pivot(index='method',columns=['months','factors'],values='rejections').loc[ORDER].to_string())
    return out

if __name__=='__main__':compare(Path(__file__).resolve().parent)
