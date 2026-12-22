"""Generate Appendix A and the paired size comparison."""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
def rounded(value):
    return str(Decimal(f'{value:.9f}').quantize(Decimal('0.01'),rounding=ROUND_HALF_UP))

import pandas as pd
from scipy.stats import binom
from empirical_table import methods,title
from size_summary import EXT
ROOT=Path(__file__).resolve().parent
def read(folder=ROOT):
    data=pd.read_csv(folder/'Size_comparison_v50.csv')
    nr=int(data.replications.unique().item())
    assert data.sign_draws.unique().item()==199 and len(data)==384
    return data,nr

def details(data,which='bootstrap_pct'):
    lines=[r'''\setlength{\tabcolsep}{0.5pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l*{12}{r}@{}}
\toprule
 &\multicolumn{6}{c}{Three factors} &\multicolumn{6}{c}{Five factors}\\
\cmidrule(lr){2-7}\cmidrule(lr){8-13}
 &\multicolumn{3}{c}{AR} &\multicolumn{3}{c}{SAR} &\multicolumn{3}{c}{AR} &\multicolumn{3}{c}{SAR}\\
\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(l){11-13}
Test & G & $t_3$ & Mix & G & $t_3$ & Mix & G & $t_3$ & Mix & G & $t_3$ & Mix\\''']
    d=data.set_index(['T','N','factors','dep','law','method']).sort_index()
    for tag,t,n in [('A',80,120),('B',120,240)]:
        lines += [r'\midrule', r'\multicolumn{13}{c}{Panel '+tag+r'. $T='+str(t)+'$, $N='+str(n)+r'$}\\',r'\midrule']
        for k in EXT:
            p=[d.loc[(t,n,m,dep,law,k),which] for m in (3,5) for dep in ('AR','SAR') for law in ['N','t3','Mix']]
            lines.append(' & '.join([methods[k]]+[f'{v:.2f}' for v in p])+r'\\')
    lines+=[r'\bottomrule',r'\end{tabular*}']
    return '\n'.join(lines)
def appendix_table(data):
    return r'''\begin{table}[!htbp]
\centering
\caption{Empirical size (\%) of the ten benchmark tests under the restricted-residual wild bootstrap of Section~\ref{emp}.}\label{tab:bootbench}
\linespread{1.0}\selectfont
\renewcommand{\arraystretch}{1.0}
'''+details(data)+r'''
\par\smallskip
\begin{minipage}{\linewidth}\textit{Notes.} For each of the 2,000 null samples per design in Table~\ref{tab:size}, all ten tests share 199 draws. As in~\eqref{benchdraw} of Section~\ref{emp}, we multiply the vector of restricted residuals at each date by an independent Rademacher sign and refit the null model. Under~\eqref{bootm} and~\eqref{bootp} in Section~\ref{sec:sign}, a test rejects at $5\%$ if the observed statistic is among the ten largest of the 200 values after breaking ties. G, $t_3$ and Mix denote Gaussian, multivariate $t_3$ and normal mixture errors.\end{minipage}
\end{table}'''

def paired_table(data):
    lines=[r'''\setlength{\tabcolsep}{.8pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l*{7}{r}@{}}
\toprule
 &\multicolumn{2}{c}{Mean size (\%)} &\multicolumn{2}{c}{Mean abs.\ error} &\multicolumn{3}{c}{Wild bootstrap}\\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-8}
Test & Original & Bootstrap & Original & Bootstrap & Min (\%) & Max (\%) & In interval\\
\midrule''']
    nr=int(data.replications.unique().item())
    lo,hi=binom.ppf([.025,.975],nr,.05)
    for k in EXT:
        d=data[data.method==k]
        x=d.published_pct
        y=d.bootstrap_pct
        count=int(d.bootstrap_rejections.between(lo,hi).sum())
        row=[x.mean(),y.mean(),(x-5).abs().mean(),(y-5).abs().mean(),y.min(),y.max()]
        lines.append(' & '.join([methods[k]]+[rounded(v) for v in row]+[f'{count}/24'])+r'\\')
    lines+=[r'\bottomrule',r'\end{tabular*}']
    return '\n'.join(lines)
def disagreement(data):
    lines=[r'''\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l*{5}{r}@{}}
\toprule
Test & Both reject & Original only & Bootstrap only & Neither & Change (pp)\\
\midrule''']
    for k in EXT:
        d=data[data.method==k]
        u=d.published_only.sum()
        v=d.bootstrap_only.sum()
        both=d.bootstrap_rejections.sum()-v
        n=d.replications.sum()
        neither=n-u-v-both
        assert both==d.published_rejections.sum()-u and neither>=0
        lines.append(' & '.join([methods[k]]+[f'{a:,}' for a in (both,u,v,neither)]+['$'+('+' if v>=u else '')+rounded(100*(v-u)/n)+'$'])+r'\\')
    lines+=[r'\bottomrule',r'\end{tabular*}']
    return '\n'.join(lines)
def paired_details(data,t,n):
    grid=data.set_index(['T','N','factors','dep','law','method']).sort_index()
    lines=[r'''\setlength{\tabcolsep}{0.5pt}
\renewcommand{\arraystretch}{1.17}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}ll*{12}{r}@{}}
\toprule
 & &\multicolumn{6}{c}{Three factors} &\multicolumn{6}{c}{Five factors}\\
\cmidrule(lr){3-8}\cmidrule(l){9-14}
 & &\multicolumn{3}{c}{AR} &\multicolumn{3}{c}{SAR} &\multicolumn{3}{c}{AR} &\multicolumn{3}{c}{SAR}\\
\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(lr){9-11}\cmidrule(l){12-14}
Test & Rule & G & $t_3$ & Mix & G & $t_3$ & Mix & G & $t_3$ & Mix & G & $t_3$ & Mix\\
\midrule''']
    for i,k in enumerate(EXT):
        if i:lines.append(r'\addlinespace[5pt]')
        for name,rule,col in [(methods[k],'Original','published_pct'),('',r'\textcolor{teal}{Bootstrap}','bootstrap_pct')]:
            v=[grid.loc[(t,n,m,dep,law,k),col] for m in (3,5) for dep in ('AR','SAR') for law in ('N','t3','Mix')]
            line=[f'{a:.2f}' for a in v]
            if not name:line=[r'\textcolor{teal}{'+a+'}' for a in line]
            lines.append(' & '.join([name,rule]+line)+r'\\')
    lines.append(r'\bottomrule'+'\n'+r'\end{tabular*}')
    return '\n'.join(lines)

def panels(data):
    out=[]
    for tag,t,n in [('A',80,120),('B',120,240)]:
        out.append(r'\newpage'+'\n'+title(r'Empirical size for \textit{T} = '+str(t)+r' and \textit{N} = '+str(n), 'TABLES 2 AND A.1 / PANEL '+tag))
        out.append(r"""Each pair of rows compares the original rejection rule in Table 2 with the \textcolor{teal}{wild bootstrap} in Table A.1. Each column reports rejection percentages for the same 2,000 samples under the null at the nominal level of $5\%$.\par\bigskip
\begingroup
"""+paired_details(data,t,n)+r"""
\par\endgroup
\bigskip
G, $t_3$ and Mix denote Gaussian errors, multivariate $t$ errors with three degrees of freedom and a normal mixture. AR and SAR denote the autoregressive and spatial autoregressive correlation structures in Table 2.\par\medskip
For each panel, all ten tests use the same 199 sign vectors. Each sign multiplies all residuals at a given date. We reject when the observed statistic is among the ten largest of the 200 values. The Monte Carlo standard error at $5\%$ is 0.49 percentage points per cell.\par\medskip
Table 2 already reports the results of the wild bootstrap for all six spatial median tests.""")
    return '\n'.join(out)

def standalone(data):
    assert tuple(binom.ppf([.025,.975],2000,.05))==(81,120)
    assert data.replications.eq(2000).all() and data.sign_draws.eq(199).all()
    return r"""\RequirePackage{fix-cm}
\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\renewcommand{\rmdefault}{ptm}
\usepackage[a4paper,margin=.78in]{geometry}
\usepackage{amsmath,bm,booktabs,microtype,xcolor}
\definecolor{ink}{HTML}{163550}
\definecolor{teal}{HTML}{007168}
\setlength{\parindent}{0pt}
\pagestyle{empty}
\renewcommand{\arraystretch}{1.38}
\begin{document}
""" +title('Empirical size with and without the wild bootstrap','PAIRED COMPARISON')+r"""
Tables 2 and A.1 use the same 2,000 null samples in each of 24 designs. The restricted-residual wild bootstrap in Section 6, equation (35), uses 199 draws per sample. At each date a common Rademacher sign multiplies all restricted residuals before we refit the null model. We use the upper-tail counts in Section 2.3, equations (11a) and (11b), at the $5\%$ level.\par\medskip
""" +paired_table(data)+r"""
\par\medskip
We report the mean absolute deviation of empirical size from $5\%$ across the 24 designs, in percentage points. The last column counts designs in which the bootstrap rejection rate lies in the central $95\%$ binomial interval from $4.05\%$ to $6.00\%$ (81 to 120 rejections in 2,000 trials). The interval applies to each design separately, without adjustment for multiple comparisons.\par\bigskip
{\large\color{ink}\bfseries Joint rejection decisions}\par\smallskip
"""+disagreement(data)+r"""
\par\medskip
The first four columns report the number of panels for each pair of decisions. The final column gives the bootstrap rejection rate minus the original rejection rate in percentage points (pp).
"""+panels(data)+r"""
\end{document}
"""
if __name__=='__main__':
    d,nr=read()
    assert nr==2000
    (ROOT.parent/'diagnostics'/'Bootstrap_size_v50.tex').write_text(standalone(d))
    doc=(ROOT.parent/'ET_SpatialMedian_Alpha_v50.tex').read_text()
    assert appendix_table(d) in doc
    tab1=doc[doc.index(r'\label{tab:size}'):doc.index(r'\section{Empirical')]
    original=details(d,'published_pct')
    lines=[j for j in original.splitlines() if j.count('&')==12 and not j.startswith('Test')]
    assert len(lines)==20 and all(j in tab1 for j in lines), 'Original frequencies must reproduce Table 2'
    print('Verified all 240 benchmark rejection percentages in the appendix.')
