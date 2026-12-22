"""Residual kurtosis under an i.i.d. Gaussian reference, conditional on the design."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from common_scores import data
root=Path(__file__).resolve().parent
B=99999
def statistic(x):
    squares=x*x
    return x.shape[0]*(squares*squares).sum(0)/(squares.sum(0)**2)
def recalculate(folder):
    y,f=data(folder)
    t,n=y.shape
    out=pd.DataFrame({'portfolio':y.columns})
    for m in (3,5):
        x=np.column_stack([np.ones(t),f.values[:,:m]])
        q=np.linalg.qr(x,mode='reduced')[0]
        resid=y.values-q@(q.T@y.values)
        np.testing.assert_allclose(resid,y.values-x@np.linalg.lstsq(x,y.values,rcond=None)[0],atol=1e-11)
        obs=statistic(resid)
        # Use the same underlying Gaussian draws for both factor designs.
        rng=np.random.default_rng(691311)
        null=[]
        for j in range(0,B,2000):
            a=rng.standard_normal((min(2000,B-j),t)).T
            null.append(statistic(a-q@(q.T@a)))
        sim=np.sort(np.concatenate(null))
        assert len(sim)==B
        ranks=B+1-np.searchsorted(sim,obs,side='left')
        out['K_F%d'%m]=obs
        out['rank_F%d'%m]=ranks
        out['p_F%d'%m]=ranks/(B+1)
    out.to_csv(root/'tail_diagnostic.csv',index=False,float_format='%.12g')

def draw():
    a=pd.read_csv(root/'tail_diagnostic.csv')
    assert len(a)==100 and a.portfolio.is_unique
    d=pd.DataFrame({'lower':np.arange(20)/20,'upper':np.arange(1,21)/20})
    for m in (3,5):
        rk=a['rank_F%d'%m].values
        p=a['p_F%d'%m].values
        np.testing.assert_array_equal(rk/(B+1),p)
        h=np.bincount((rk-1)//5000,minlength=20)
        assert h.sum()==100 and (p<=.05).sum()==h[0]
        d['F%d'%m]=h
        print(m,h,'median K',np.median(a['K_F%d'%m]))
    d.to_csv(root/'tail_histogram.csv',index=False)
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'mathtext.fontset':'dejavusans','text.color':'#182736','axes.labelcolor':'#182736'})
    fig,axes=plt.subplots(1,2,figsize=(12.4,4.25),sharey=True)
    fig.subplots_adjust(left=.082,right=.978,top=.881,bottom=.195,wspace=.127)
    maxh=max(d.F3.max(),d.F5.max())
    for ax,m in zip(axes,[3,5]):
        h=d['F%d'%m].to_numpy()
        ax.set_axisbelow(True)
        ax.bar(np.arange(20)*.05+.025,h,width=.0478,color=['#00795A']+['#1163AE']*19,linewidth=0)
        ax.set_xlim(0,1)
        ax.set_ylim(0,1.135*maxh)
        ax.set_xticks(np.arange(0,1.01,.2),['%.1f'%v for v in np.arange(0,1.01,.2)])
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
        ax.grid(axis='y',color='#D6DFE7',lw=1)
        ax.text(.069,h[0]+.01*maxh,'%d portfolios (%d%%)'%(h[0],h[0]),ha='left',va='bottom',fontsize=13.8,color='#005F49')
        ax.set_xlabel(r'$p$-value',fontsize=15)
        if m==3:ax.set_ylabel('Number of portfolios',fontsize=15)
        for k in ['top','right']:ax.spines[k].set_visible(False)
        for k in ['left','bottom']:ax.spines[k].set_color('#7B91A1')
        ax.tick_params(colors='#233950',labelsize=13)
        ax.set_title('Three-factor model' if m==3 else 'Five-factor model',fontsize=16,pad=9)
    fig.savefig(root.parent/'residual_kurtosis.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',type=Path,help='Recompute scores from the verified returns first')
    a=ap.parse_args()
    if a.data:recalculate(a.data)
    draw()
