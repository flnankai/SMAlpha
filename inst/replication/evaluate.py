from pathlib import Path
import argparse,time
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from simulate import scenarios
from calibrate import critical,rejection
from alpha import FOUR_WEIGHTS,Panel,refit_test
from simulate import make_sample,B

sc=list(scenarios())
base=['L2','L4','L6','Linf','two']
cols=base+['four','endpoints_ratio']
keys=['T','N','law','dep','s','p']
def bands(x):
    return dict(sparse=x.s<=3,inter=x.s.between(4,12),middle=x.s.isin([18,24,40]),
                dense=x.s>=x.N/2,full=x.s==x.N,all=x.s>0)
def tabulate(src,arr,cols,save=True):
    sizes=[];powers=[];cutoffs=[];cal={}
    for j,par in enumerate(sc):
        t,n,l,d,s,p,_=par
        k=(t,n,l,d,p)
        raw=arr['cell%02d'%j]
        if s==0:
            c,r=cal[k]=critical(raw)
            np.testing.assert_allclose(rejection(raw,c,r).mean(0),.05)
            sizes.append([*par[:-1],len(raw),*(raw<=10).mean(0)])
            for i,u in enumerate(cols):
                cutoffs.append([*k,u,c[i],r[i]])
        else:
            c,r=cal[k]
            powers.append([*par[:-1],len(raw),*rejection(raw,c,r).mean(0)])
    sz=pd.DataFrame(sizes,columns=keys+['rep']+cols)
    pw=pd.DataFrame(powers,columns=keys+['rep']+cols)
    cut=pd.DataFrame(cutoffs,columns=['T','N','law','dep','p','method','boundary_rank','tie_probability'])
    summary=pd.DataFrame({a:pw.loc[mask,cols].mean(0) for a,mask in bands(pw).items()})
    summary['size']=sz[cols].mean()
    if save:
        for name,df in [('sizes',sz),('powers',pw),('cutoffs',cut),('summary',summary.rename_axis('method').reset_index())]:
            df.to_csv(src+'_'+name+'.csv',index=False,float_format='%.12g')
    return summary,pw,sz,cut
def one(args):
    j,start,end,offset=args
    par=sc[j]
    out=[]
    for i in range(start,end):
        F,Y,rng=make_sample(par,j,offset+i)
        S=rng.choice([-1.,1.],size=(B,len(Y)))
        panel=Panel(Y,F)
        import copy
        twin=copy.deepcopy(rng)
        p=refit_test(panel,S,rng)
        w=FOUR_WEIGHTS
        a=refit_test(panel,S,twin,weights=(w[0],0,0,w[3]))
        np.testing.assert_array_equal(p[:5],a[:5])
        out.append(np.rint(np.r_[p,a[-1]]*(B+1)).astype(np.uint8))
    return np.array(out)

def run(src,workers,regen):
    file=src+'_ranks.npz'
    if regen:
        offset,m,r={'primary':(0,2000,1000),'check':(280000,1000,300)}[src]
        arr={}
        with ProcessPoolExecutor(max_workers=workers) as q:
            for j,par in enumerate(sc):
                n=r if par[4] else m
                jobs=[(j,i,min(i+10,n),offset) for i in range(0,n,10)]
                arr['cell%02d'%j]=np.vstack(list(q.map(one,jobs)))
                print(src,j,par[:6],flush=True)
        np.savez_compressed(file,**arr)
    with np.load(file) as arr:
        z,*_=tabulate(src,arr,cols)
        print(z.round(5).to_string())
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('src',choices=['primary','check'])
    ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--regenerate',action='store_true',help='Refit all panels from seeds')
    a=ap.parse_args()
    run(a.src,a.workers,a.regenerate)
