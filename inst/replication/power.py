"""Regenerate the four one-page power figures from the crossed experiment."""
from pathlib import Path
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
root=Path(__file__).resolve().parent
out=root.parent
ink='#192f46'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,
    'axes.labelcolor':ink,'axes.edgecolor':'#95a9c3','axes.linewidth':.55,
    'xtick.color':ink,'ytick.color':ink,'xtick.major.size':0,'ytick.major.size':0,
    'lines.solid_capstyle':'round','lines.dash_capstyle':'round',
    'mathtext.fontset':'dejavusans','axes.axisbelow':True})
laws=[('N','Gaussian'),('t3',r'$t_3$'),('Mix','Normal mixture')]
styles={
    'SM_L2':      (r'$L^{\mathrm{SM}}_{2}$',                         '#0069bc','-'),
    'SM_L4':      (r'$L^{\mathrm{SM}}_{4}$',                         '#d65300','-'),
    'SM_L6':      (r'$L^{\mathrm{SM}}_{6}$',                         '#007a54',(0,(5,2))),
    'SM_Linf':    (r'$L^{\mathrm{SM}}_{\infty}$',                    '#bb278a','-'),
    'SM_L246inf': (r'$L^{\mathrm{SM}}_{2,4,6,\infty}$',            '#112b4d','-'),
    'SM_L2inf':   (r'$L^{\mathrm{SM}}_{2,\infty}$',                '#d07500',(0,(5.1,2.4))),
    'OB_L2inf':   (r'$L^{\mathrm{OB}}_{2,\infty}$',  '#c62450',(0,(3.1,1.7,1,1.7))),
    'OB_Linf':    (r'$L^{\mathrm{OB}}_{\infty}$',    '#9953b3',(0,(1.2,2.3))),
    'LFM':        ('LFM',                            '#00734c',(0,(3.8,2.3))),
    'LS_L246inf': (r'$L^{\mathrm{LS}}_{2,4,6,\infty}$','#008a8d','-'),
    'PY':         ('PY',                             '#a74828',(0,(5,2,1,2))),
    'FLLM':       (r'$L^{\mathrm{FLLM}}_\infty$',   '#ad398a',(0,(3,2.6))),
    'XZ5':        (r'XZ$(5)$',                       '#516590','-'),
    'AT10':       (r'AT$(10)$',                      '#789632',(0,(4.8,1.8,1,1.8))),
    'FLY':        ('FLY',                            '#867047',(0,(6.7,2.4))),
    'YYX':        ('YYX',                            '#675a89',(0,(1.2,2))),
}
norms=['SM_L2','SM_L4','SM_L6','SM_Linf']
# Group the spatial procedures in the first legend row. The second row
# contains the other seven benchmarks. Marker offsets separate near ties.
benchmarks = {
    # method        marker  offset  weight depth
    'SM_L246inf': (None,     0,     1.42,   6),
    'SM_L2inf':   (None,     0,     1.10,   7),
    'OB_L2inf':   ('s',      2,      .88,   8),
    'OB_Linf':    ('o',      1,      .72,   3),
    'SM_L2':      (None,     0,     1.08,   4),
    'LFM':        ('o',      0,      .86,   5),
    'LS_L246inf': ('s',      1,      .72,   3),
    'PY':         (None,     0,      .72,   3),
    'FLLM':       ('^',      0,      .72,   3),
    'XZ5':        ('D',      2,      .72,   3),
    'AT10':       ('v',      1,      .72,   3),
    'FLY':        ('x',      2,      .72,   3),
    'YYX':        ('P',      1,      .72,   3),
}
# Use one sample size in each figure.
sample_sizes = [(80,120),(120,240)]
row_pairs = [(3,'AR'),(3,'SAR'),(5,'AR'),(5,'SAR')]

def page(df,combined,t,n):
    """Show every support size for a single panel dimension."""
    names=list(benchmarks) if combined else norms
    height=8.33
    fig=plt.figure(figsize=(6,height))
    left,dx,dy=.725,.128,.122
    top=height-.317
    bottom=1.176 if combined else .913
    ph=(top-bottom-3*dy)/4
    width=(6-left-.065-2*dx)/3
    handles={}
    markers=dict(SM_L2='o',SM_L4='s',SM_L6='^',SM_Linf='D')
    for j,(_,label) in enumerate(laws):
        x=left+j*(width+dx)
        fig.add_artist(Rectangle((x/6,(top+.047)/height),width/6,.244/height,
                   transform=fig.transFigure,edgecolor='none',facecolor='#e7eef6'))
        fig.text((x+width/2)/6,(top+.165)/height,label,ha='center',va='center',
                 fontsize=9.85,fontweight='bold')
    grid=[1,2,3,4,6,9,12,18,24,40,60,120]+([240] if n==240 else [])
    ticks=[1,2,4,9,24,60,120] if n==120 else [1,2,4,9,24,60,240]
    for i,(p,dep) in enumerate(row_pairs):
        base=top-(i+1)*ph-i*dy
        fig.add_artist(Rectangle((.001,base/height),.040,ph/height,
                       transform=fig.transFigure,edgecolor='none',facecolor='#e7eef6'))
        fig.text(.021,(base+ph/2)/height,rf'$p={p}$    {dep}',rotation=90,
                 ha='center',va='center',fontsize=9.2,fontweight='bold')
        for j,(law,title) in enumerate(laws):
            x=left+j*(width+dx)
            ax=fig.add_axes([x/6,base/height,width/6,ph/height])
            a=df.loc[(df['T']==t)&(df.N==n)&(df.p==p)&(df.dep==dep)&(df.law==law)].sort_values('s')
            if list(a.s)!=grid or not (a.rep==1000).all():
                raise ValueError(f"Unexpected support grid or replication count for {(t,n,p,dep,law)}")
            ax.set_xscale('log')
            ax.set_xlim(.865,1.23*n)
            ax.set_ylim(-2.2,102.2)
            ax.set_xticks(ticks,labels=[str(s) for s in ticks])
            ax.xaxis.set_minor_locator(NullLocator())
            ax.set_yticks(range(0,101,25),labels=[f'{v}%' for v in range(0,101,25)])
            ax.tick_params(labelleft=(j==0),labelbottom=(i==3),pad=2.65,labelsize=8.1)
            ax.grid(axis='y',color='#c9d7e6',lw=.48)
            ax.grid(axis='x',color='#dee7f1',lw=.38)
            for name in names:
                label,color,dashes=styles[name]
                mark,offset,weight,depth=benchmarks[name] if combined else (markers[name],0,1.36,4)
                kw=dict(color=color,lw=weight,ls=dashes,marker=mark,
                        ms=(2.95 if mark in ['x','P'] else 2.5) if combined else 3.18,
                        mfc=color if mark in ['P','x'] or name=='LFM' else 'white',
                        mec=color,mew=.74)
                ax.plot(a.s,a[name]*100,markevery=(offset,3 if combined else 1),label=label,zorder=depth,**kw)
                if i==0 and j==0: handles[name]=Line2D([],[],label=label,**kw)
    fig.text(.556,(base-.364)/height,r'Number of nonzero alphas, $s$ (log scale)',
             fontsize=9.45,ha='center',va='center')
    items=list(handles.values())
    if combined:
        # Each row is centred independently so both stay inside the page.
        for row,level in [(items[:6],.462),(items[6:],.150)]:
            fig.legend(handles=row,loc='center',bbox_to_anchor=(.50,level/height),
                       ncol=len(row),fontsize=9.1,frameon=False,
                       handlelength=1.96,handletextpad=.36,columnspacing=.81,
                       markerscale=1.16)
    else:
        fig.legend(handles=items,loc='center',bbox_to_anchor=(.5,.185/height),
                   ncol=len(items),fontsize=10.4,frameon=False,
                   handlelength=2.64,handletextpad=.5,columnspacing=1.60)
    return fig

def crossed_figure(df,combined):
    """One vector figure per sample size."""
    if len(df)!=300:
        raise ValueError("The crossed experiment requires 300 alternative cells.")
    names=list(benchmarks) if combined else norms
    if not df[names].apply(lambda col:col.between(0,1).all()).all():
        raise ValueError("Powers must be between zero and one.")
    title='Size-corrected power at the 5% level' if combined else 'Power of the spatial median tests'
    suffix='Power_Comparison' if combined else 'Spatial_Norms'
    for k,(t,n) in enumerate(sample_sizes):
        num=1+k+2*int(combined)
        filename=f'Figure{num}_{suffix}_T{t}_v50.pdf'
        meta={'Title':f'{title}, T = {t}, N = {n}','Author':'Ping Zhao and Long Feng',
              'CreationDate':None,'ModDate':None}
        with mpl.rc_context({'pdf.fonttype':42,'pdf.compression':9}):
            with PdfPages(out/filename,metadata=meta) as pdf:
                fig=page(df,combined,t,n)
                pdf.savefig(fig,facecolor='white')
                plt.close(fig)

def curves(df):
    crossed_figure(df,False)

def comparison(df):
    crossed_figure(df,True)

if __name__=='__main__':
    df=pd.read_csv(root/'power_corrected.csv')
    curves(df)
    comparison(df)
