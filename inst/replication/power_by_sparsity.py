"""Produce the paired power report for the fixed four-norm test. Run after weight_mc.py."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from alpha import FOUR_WEIGHTS
from evaluate import bands,keys
P=Path(__file__).resolve().parent
OUT=P.parent/'diagnostics'
OUT.mkdir(exist_ok=True)
win='four'
assert FOUR_WEIGHTS==(40,25,25,10)
def csv(stem):return pd.read_csv(P/(stem+'.csv'))
p=csv('primary_powers')
c=csv('check_powers')
m=csv('power_corrected')
p=p.merge(m[keys+['SM_L246inf','OB_L2inf','LFM','SM_L2inf']],on=keys,validate='one_to_one')
np.testing.assert_allclose(p[win],p.SM_L246inf,atol=1.e-10)
np.testing.assert_allclose(p.two,p.SM_L2inf,atol=1.e-10)
b=pd.concat([csv('primary_paired'),csv('check_paired')]).set_index(['sample','law','band','benchmark'])
def g(src,l,tag,method):return b.loc[(src,l,tag,method)]
assert p.shape[0]==c.shape[0]==300
order=['sparse','inter','middle','dense','full']
def row(items,bold=False):
    if bold:items=[r'\textbf{'+a+'}' for a in items]
    return ' & '.join(items)+r'\\'
def block(rows):return '\n'.join(rows)
def percent(x):return '%.2f'%(100*x)
def diff(z):return r'$%+.2f$\,(%.2f)'%(100*z.difference,100*z.paired_mcse)
def meanrow(cells,title,test,bold=False):
    z=[percent(cells.loc[f,test].mean()) for k,f in bands(cells).items() if k in order]
    return row([title]+z,bold)
def abs_table():
    rows=[]
    for l,desc in [('All','All three distributions'),('Heavy',r'$t_3$ and normal mixture')]:
        if rows:rows.append(r'\midrule')
        rows.append(r'\multicolumn{6}{@{}l}{\itshape '+desc+r'}\\[2pt]')
        h=p if l=='All' else p[p.law!='N']
        for method,name in [(win,r'$L^{\mathrm{SM}}_{2,4,6,\infty}$'),
            ('two',r'$L^{\mathrm{SM}}_{2,\infty}$, weights $(0.50,0.50)$'),('endpoints_ratio',r'$L^{\mathrm{SM},80/20}_{2,\infty}$, weights $(0.80,0.20)$'),
            ('OB_L2inf',r'OBES combination'),('L2',r'$L^{\mathrm{SM}}_2$ alone')]:
            rows.append(meanrow(h,name,method,method==win))
            if method==win:
                for k in order: np.testing.assert_allclose(h.loc[bands(h)[k],win].mean(),g('primary',l,k,'two').power_selected)
    return block(rows)
def paired_table():
    lines=[]
    for src,desc in [('primary','Main experiment'),('check','Independent sample')]:
        if lines:lines.append(r'\midrule')
        lines.append(r'\multicolumn{6}{@{}l}{\itshape '+desc+r'}\\[2pt]')
        for test,name in [('two',r'$L^{\mathrm{SM}}_{2,\infty}$'),('endpoints_ratio',r'$L^{\mathrm{SM},80/20}_{2,\infty}$'),('OB_L2inf','OBES')]:
            if src=='check' and test=='OB_L2inf':continue
            lines.append(row([name]+[diff(g(src,'All',k,test)) for k in order]))
    return block(lines)
def numbers():
    h=[]
    for l,name in [('N','Gaussian'),('t3',r'$t_3$'),('Mix','Mixture')]:
        if h:h.append(r'\addlinespace[3pt]')
        for j,(tag,display) in enumerate([('inter',r'$4,6,9,12$'),('middle',r'$18,24,40$'),('dense',r'$s\ge N/2$'),('full',r'$s=N$')]):
            a=g('primary',l,tag,'two');o=g('primary',l,tag,'OB_L2inf')
            h.append(row([name if not j else '',display,percent(a.power_selected),diff(a),f'{int(a.wins)}/{int(a.cells)}',
                          diff(o),f'{int(o.wins)}/{int(o.cells)}']))
    return block(h)
def figure():
    ink='#173452'
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,
        'axes.labelcolor':ink,'axes.edgecolor':'#96a9ba','axes.linewidth':.58,
        'xtick.color':ink,'ytick.color':ink,'ytick.major.size':0,
        'lines.solid_capstyle':'round','lines.dash_capstyle':'round','axes.axisbelow':True})
    entries=[('two',r'$L^{\mathrm{SM}}_{2,\infty}$','#145ca2','-','o'),
             ('OB_L2inf','OBES combination','#ad2852',(0,(4,2)),'s'),
             ('endpoints_ratio',r'$L^{\mathrm{SM},80/20}_{2,\infty}$','#99510b',(0,(1.1,1.9)),'D')]
    fig,axes=plt.subplots(2,3,figsize=(10.5,5.48),sharey=True)
    fig.subplots_adjust(top=.852,bottom=.115,left=.074,right=.989,wspace=.085,hspace=.29)
    out=[]
    for i,t in enumerate([80,120]):
        for j,(l,name) in enumerate([('N','Gaussian'),('t3',r'$t_3$'),('Mix','Normal mixture')]):
            ax=axes[i,j]
            n=120*(i+1)
            data=p[(p['T']==t)&(p.law==l)]
            assert (data.groupby('s').size()==4).all()
            values=data.groupby('s').mean(numeric_only=True)
            ax.axhline(0,color='#667788',lw=.87)
            ax.grid(axis='y',lw=.48,color='#d4dee6')
            ax.set_xscale('log')
            ax.set_xlim(.92,n*1.14)
            ax.set_xticks([1,2,4,9,18,40,120]+([240] if i else []))
            ax.set_xticklabels(['1','2','4','9','18','40','120']+(['240'] if i else []))
            ax.xaxis.set_minor_locator(NullLocator())
            ax.spines[['top','right']].set_visible(False)
            ax.tick_params(axis='x',labelsize=9,length=2.5)
            if i==0:ax.set_title(name,weight='bold',size=12,pad=7)
            ax.text(.96,.905,r'$T=%d,\ N=%d$'%(t,n),transform=ax.transAxes,ha='right',va='center',
                    fontsize=9.6,color='#3e4e60',bbox=dict(facecolor='white',pad=1.0,edgecolor='none',alpha=.84))
            for lab,desc,color,style,mark in entries:
                curve=100*(values[win]-values[lab])
                ax.plot(values.index,curve,color=color,lw=1.55,ls=style,marker=mark,markersize=3.5,
                    mec=color,mew=.9,mfc='white',label=desc)
                for x,v in curve.items():out.append((t,n,l,x,lab,v))
    hnd,leg=axes[0,0].get_legend_handles_labels()
    fig.legend(hnd,leg,ncol=3,loc='upper center',frameon=False,fontsize=10.6,
               bbox_to_anchor=(.538,1.009),handlelength=2.6,columnspacing=1.9)
    vals=np.array([r[-1] for r in out])
    step=2 if np.ptp(vals)<=18 else 3
    lower=np.floor((vals.min()-.4)/step)*step
    upper=np.ceil((vals.max()+1.7)/step)*step
    axes[0,0].set_yticks(np.arange(lower,upper+.1,step))
    axes[0,0].set_ylim(lower-.25,upper+.25)
    fig.text(.013,.484,'Power gain (percentage points)',rotation=90,ha='center',va='center',fontsize=11)
    fig.text(.534,.008,r'Number of nonzero alphas $s$ (log scale)',ha='center',va='bottom',fontsize=11)
    fig.savefig(OUT/'weight_differences.png',dpi=350,facecolor='white')
    plt.close(fig)
    assert len(out)==225
    pd.DataFrame(out,columns=['T','N','law','s','benchmark','gain_in_percentage_points']).to_csv(P/'weight_differences.csv',float_format='%.12g',index=False)
def build():
    figure()
    tex=r"""\RequirePackage{fix-cm}
\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\renewcommand{\rmdefault}{ptm}
\usepackage[a4paper,margin=.83in,footskip=26pt]{geometry}
\usepackage{amsmath,booktabs,graphicx,microtype,xcolor}
\definecolor{ink}{HTML}{163550}
\definecolor{teal}{HTML}{007168}
\usepackage[hidelinks]{hyperref}
\hypersetup{pdftitle={Fixed Cauchy weights and power in high-dimensional factor models},pdfauthor={Ping Zhao and Long Feng}}
\renewcommand{\arraystretch}{1.10}
\setlength{\tabcolsep}{3.3pt}
\setlength{\parindent}{0pt}
\newcommand{\heading}[1]{\noindent{\color{teal}\small\bfseries SPATIAL MEDIAN TESTS\quad /\quad POWER BY SPARSITY\hfill ZHAO AND FENG}\par\vspace{4pt}{\color{ink}\hrule}\vspace{13pt}{\fontsize{19}{21}\selectfont\bfseries\color{ink}#1}\par\medskip}
\newcommand{\subtitle}[1]{\par\vspace{11pt}{\large\color{ink}\bfseries #1}\par\smallskip}
\newcommand{\tophead}{\toprule & $1,2,3$ & $4,6,9,12$ & $18,24,40$ & $s\ge N/2$ & $s=N$\\\midrule}
\begin{document}
\heading{Power of the Cauchy combination $L^{\mathrm{SM}}_{2,4,6,\infty}$}
The Cauchy weights are $(0.40,0.25,0.25,0.10)$ for $L^{\mathrm{SM}}_2$, $L^{\mathrm{SM}}_4$, $L^{\mathrm{SM}}_6$ and $L^{\mathrm{SM}}_\infty$, respectively. We fix them across all support sizes, distributions, factor specifications and correlation structures. All comparisons use a common empirical size of $5\%$.
\subtitle{Power by number of nonzero alphas (percent)}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrr@{}}
\tophead
@@POWER@@
\bottomrule
\end{tabular*}
\par\smallskip
{\small Each entry gives the mean power across the indicated designs. The last column is a subset of the preceding column. OBES denotes the combination of the quadratic spatial-sign test and the $L^{\mathrm{OB}}_\infty$ test proposed by Zhao, Feng, Wang and Wang (2026).}
\subtitle{Power of $L^{\mathrm{SM}}_{2,4,6,\infty}$ minus benchmark power (percentage points)}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrr@{}}
\tophead
@@PAIRS@@
\bottomrule
\end{tabular*}
\par\smallskip
{\small Parentheses give paired Monte Carlo standard errors for averages over all three error distributions. In each of 1,000 bootstrap replications, we recalibrate all tests on resampled null panels and resample the alternatives independently for each support size. The tests use the same samples and each design uses the same calibration across support sizes.}
\subtitle{Design and interpretation}
For $L^{\mathrm{SM}}_{2,\infty}$, 50/50 denotes equal weights of $0.50$ on $L^{\mathrm{SM}}_2$ and $L^{\mathrm{SM}}_\infty$. The 80/20 weights preserve the ratio of these two weights in $L^{\mathrm{SM}}_{2,4,6,\infty}$. \par\smallskip The main experiment uses 2,000 null panels per design and 1,000 alternative panels per support size. The independent sample uses 1,000 and 300, respectively. Both use 199 sign draws per panel. The two sample sizes are $(T,N)=(80,120)$ and $(120,240)$. Each is crossed with three and five factors, AR and SAR dependence, and Gaussian, $t_3$ and normal mixture errors.
\newpage
\heading{Power differences by number of nonzero alphas}
Each curve reports the power of $L^{\mathrm{SM}}_{2,4,6,\infty}$ minus that of the indicated test, averaged over the three- and five-factor models and both correlation structures at each support size.
\par\medskip
\includegraphics[width=\linewidth]{weight_differences.png}
\subtitle{Comparisons with the two adaptive benchmarks}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrrr@{}}
\toprule
 & & $L^{\mathrm{SM}}_{2,4,6,\infty}$ & \multicolumn{2}{c}{Versus $L^{\mathrm{SM}}_{2,\infty}$} & \multicolumn{2}{c}{Versus OBES}\\
\cmidrule(lr){4-5}\cmidrule(l){6-7}
Law & Size $s$ & Power (\%) & Gain (SE) & Count & Gain (SE) & Count\\
\midrule
@@NUMBERS@@
\bottomrule
\end{tabular*}
\par\smallskip
{\small Gains and paired standard errors are in percentage points. Each count gives the number of cases in which $L^{\mathrm{SM}}_{2,4,6,\infty}$ has higher estimated power, before rounding, out of all cases compared. The groups $s\ge N/2$ and $s=N$ overlap. The curves also include $s=60$ at $N=240$, which is outside the ranges of $s$ in the tables.}
\end{document}
"""
    for key,val in [('POWER',abs_table()),('PAIRS',paired_table()),('NUMBERS',numbers())]:
        assert tex.count('@@'+key+'@@')==1
        tex=tex.replace('@@'+key+'@@',val)
    (OUT/'Power_by_Sparsity_v50.tex').write_text(tex)
if __name__=='__main__': build()
