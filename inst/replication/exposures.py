"""Descriptive cross-sections of observed studentized alpha scores."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np, pandas as pd
from empirical import data,Panel,Path,sys

def plot(Y,F):
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,2,figsize=(8.35,4.4))
    fig.subplots_adjust(left=.088,right=.98,bottom=.265,top=.91,wspace=.18)
    pal=LinearSegmentedColormap.from_list('scores',['#7a2a1c','#c9623a','#efd1b5','#f7f6ef','#b8dce0','#35849a','#073957'])
    tbl=pd.DataFrame(index=Y.columns)
    for m,ax,title in zip([3,5],axes,['Three-factor model','Five-factor model']):
        P=Panel(Y.to_numpy(),F.iloc[:,:m].to_numpy())
        V,k,a=P.score()
        z=k*V.sum(0)
        tbl['alpha'+str(m)]=a
        tbl['T'+str(m)]=z
        print(title,[(q,(np.max(abs(z))**q/(z**q).sum()),(z[:10]**q).sum()/(z**q).sum()) for q in [2,4,6]])
        im=ax.imshow(z.reshape(10,10),cmap=pal,vmin=-4.5,vmax=4.5,interpolation='nearest')
        ax.set_xticks(range(10),range(1,11))
        ax.set_yticks(range(10),range(1,11))
        ax.set_xticks(np.arange(-.5,10),minor=True)
        ax.set_yticks(np.arange(-.5,10),minor=True)
        ax.grid(which='minor',color='white',linewidth=1)
        ax.tick_params(axis='both',which='both',length=0,pad=4)
        for spine in ax.spines.values(): spine.set_visible(False)
        ax.set_xlabel('Book-to-market decile')
        if m==3: ax.set_ylabel('Size decile')
        ax.set_title(title,fontweight='bold',fontsize=12,pad=8)
        r,c=divmod(np.abs(z).argmax(),10)
        ax.plot(c,r,marker='o',ms=7.5,markerfacecolor='none',markeredgewidth=1.1,color='white')
    cb=fig.colorbar(im,cax=fig.add_axes([.255,.079,.555,.027]),orientation='horizontal',ticks=[-4,-2,0,2,4])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2)
    tbl.to_csv('portfolio_scores.csv')
    fig.savefig('../alpha_scores.png',dpi=420,bbox_inches='tight',pad_inches=.03)
if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'data'
    plot(*data(root))
