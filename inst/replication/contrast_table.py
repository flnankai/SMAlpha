"""Generate a one-page author diagnostic from paired_power.csv and dense_power.csv."""
from pathlib import Path
import pandas as pd
import numpy as np
from alpha import FOUR_WEIGHTS

def generate(rep=Path('.')):
    data=pd.read_csv(rep/'paired_power.csv')
    heavy=data[data.law.isin(['t3','Mix'])]
    dense=heavy[heavy.s==heavy.N].sort_values(['T','p','dep','law'],ascending=[True,True,True,False])
    overall=pd.read_csv(rep/'dense_power.csv')
    assert len(dense)==16 and len(heavy)==200
    pooled=overall[(overall.law=='Heavy')&(overall.dep=='Pooled')].iloc[0]
    tests=['SM_L2','LFM','SM_L2inf','OB_L2inf','SM_L246inf']
    diffs=['LFM_minus_L2','four_minus_OB']
    out=[]
    def cell(v,places=2):
        return f'{100*v:.{places}f}'
    def gap(r,k):
        return '$%+.2f$~(%s)'%(100*r[k],cell(r['mcse_'+k]))
    def row(r):
        return ' & '.join([cell(r[k]) for k in tests]+[gap(r,k) for k in diffs])
    for index,(_,r) in enumerate(dense.iterrows()):
        if index==8: out.append(r'\midrule')
        elif index and index%4==0:out.append(r'\addlinespace[3pt]')
        tag='$t_3$' if r.law=='t3' else 'Mix'
        out.append(' & '.join([str(r['T']),str(r.p),r.dep,tag,row(r)])+r'\\')
    out.append(r'\midrule')
    out.append(r'\multicolumn{4}{l}{\textbf{Mean}} & '+row(pooled)+r'\\')
    for k in tests+diffs: np.testing.assert_allclose(pooled[k],dense[k].mean(),atol=1.e-10)
    prof=[]
    for s in sorted(heavy.s.unique()):
        vals=[]
        for t in (80,120):
            x=heavy[(heavy.s==s)&(heavy['T']==t)]
            if len(x)==0: vals.extend([r'\textemdash']*len(tests))
            else:
                assert len(x)==8
                vals.extend([cell(x[k].mean(),1) for k in tests])
        if s in [4,18]:prof.append(r'\addlinespace[3pt]')
        prof.append(str(s)+' & '+' & '.join(vals)+r'\\')
    latex=r"""\RequirePackage{fix-cm}
\documentclass[11pt,letterpaper]{article}
\usepackage[T1]{fontenc}
\usepackage[margin=.72in]{geometry}
\usepackage{booktabs,amsmath}
\usepackage{microtype}
\renewcommand{\rmdefault}{ptm}
\setlength{\parindent}{0pt}
\setlength{\tabcolsep}{3.7pt}
\pagestyle{empty}
\newcommand{\obh}{L^{\rm OB}_{2,\infty}}
\newcommand{\four}{L^{\mathrm{SM}}_{2,4,6,\infty}}
\newcommand{\tw}{L^{\mathrm{SM}}_{2,\infty}}
\newcommand{\setA}{$L^{\mathrm{SM}}_2$ & LFM & $\tw$ & $\obh$ & $\four$}
\begin{document}
{\Large\bfseries Power comparisons under heavy-tailed errors}\par
\smallskip
\textit{Three- and five-factor models\hfill Rejection rates in percent at a common size of 5\%}
\par\medskip
\textbf{A. Dense alternatives}\quad All $N$ alphas are nonzero. The two rightmost columns give paired differences in percentage points, with Monte Carlo standard errors in parentheses.\par
\smallskip
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rcllrrrrrrr@{}}
\toprule
$T$ & $p$ & Design & Law & \setA & LFM $-L^{\mathrm{SM}}_2$ & $\four-\obh$\\
\midrule
@@DENSE@@
\bottomrule
\end{tabular*}

\medskip
\textbf{B. Power by support size}\quad For each $T$ and number $s$ of nonzero alphas, we average power over both factor models, both correlation structures and both heavy-tailed distributions.\par
\smallskip
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}r*{10}{r}@{}}
\toprule
& \multicolumn{5}{c}{$T=80,\ N=120$} & \multicolumn{5}{c}{$T=120,\ N=240$}\\
\cmidrule(lr){2-6}\cmidrule(lr){7-11}
$s$ & \setA & \setA\\
\midrule
@@SUPPORT@@
\bottomrule
\end{tabular*}
\par\medskip
{\small \textit{Notes.} AR has correlation $0.4^{|i-j|}$ and SAR uses nearest-neighbor weights with coefficient $0.25$. Mix denotes the normal scale mixture. LFM is the quadratic spatial-sign test of Liu, Feng and Ma (2023). Zhao, Feng, Wang and Wang (2026) combine LFM with their $L_\infty^{\rm OB}$ test to obtain $\obh$. The test $\four$ assigns weights @@WEIGHTS@@ to $L^{\mathrm{SM}}_2$, $L^{\mathrm{SM}}_4$, $L^{\mathrm{SM}}_6$ and $L^{\mathrm{SM}}_\infty$, respectively. In each design we use 1,000 samples under the alternative and 2,000 independent samples under the null for calibration. In each of 1,000 paired bootstrap draws, we resample both sets separately and recalibrate all tests. The mean in Panel A gives equal weight to all 16 settings.}
\end{document}
"""
    dest=rep.resolve().parent/'diagnostics'
    dest.mkdir(exist_ok=True)
    (dest/'Power_Contrasts_v50.tex').write_text(latex.replace('@@WEIGHTS@@','$(' + ','.join('%.2f'%(int(v)/100) for v in FOUR_WEIGHTS) + ')$').replace('@@DENSE@@','\n'.join(out)).replace('@@SUPPORT@@','\n'.join(prof)))
if __name__=='__main__':generate()
