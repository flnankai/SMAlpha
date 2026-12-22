"""Rebuild empirical tables and the illustrated comparison from fitted results."""
import pandas as pd
import numpy as np
from pathlib import Path
from decimal import Decimal
import csv,sys
from empirical import ORDER
root=Path(__file__).resolve().parent
names=[r'$L^{\mathrm{SM}}_2$',r'$L^{\mathrm{SM}}_4$',r'$L^{\mathrm{SM}}_6$',r'$L^{\mathrm{SM}}_\infty$',r'$L^{\mathrm{SM}}_{2,\infty}$',r'$L^{\mathrm{SM}}_{2,4,6,\infty}$',
       'PY',r'$L_\infty^{\rm FLLM}$',r'$L^{\rm LS}_{2,4,6,\infty}$',r'$\mathrm{XZ}(5)$',r'$\mathrm{AT}(10)$',
       'FLY','YYX','LFM',r'$L_\infty^{\rm OB}$',r'$L_{2,\infty}^{\rm OB}$',
       r'$L^{\mathrm{SM},80/20}_{2,\infty}$',r'$L_\infty^{\rm C}$']
methods=dict(zip(ORDER,names))
assert len(methods)==18
def rows():
    with (root/'Empirical_pvalues_v50.csv').open() as inp: data=list(csv.DictReader(inp))
    assert [r['method'] for r in data]==list(methods)
    assert list(data[0])==['method','200907-202406_F3','200907-202406_F5']
    return [(methods[r['method']],[format(Decimal(r[f'200907-202406_F{m}']),'.4f') for m in (3,5)]) for r in data]

def body():
    table=[r'''\setlength{\tabcolsep}{3pt}
\begin{tabular*}{.72\linewidth}{@{\extracolsep{\fill}}lrr@{}}
\toprule
Method & FF3 & FF5\\
\midrule''']
    for j,(a,vals) in enumerate(rows()):
        if j in (6,16):table.append(r'\midrule')
        table.append(' & '.join([a]+vals)+r'\\')
    table.append(r'''\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{.72\linewidth}\textit{Note.} The sample covers July 2009 through June 2024 ($T=180$). FF3 and FF5 denote the three- and five-factor models. The last two rows use the alternative weights $(0.80,0.20)$ and a common spatial median, respectively.\end{minipage}''')
    return '\n'.join(table)
def article_table():
    return r'''\begin{table}[!htbp]
\centering\linespread{1.0}\selectfont\renewcommand{\arraystretch}{1.12}
\caption{Full-sample $p$-values for 100 US portfolios based on the wild bootstrap.}\label{tab:emp}
''' + body() + '\n'+r'\end{table}'
from common_scores import FOCUS
def matrix(scope='All',counts=False):
    from decimal import ROUND_HALF_UP
    assert scope in ('All','Matched')
    rates=pd.read_csv(root/'comparison_long.csv').set_index(['sample','months','factors','method']).sort_index()
    cols=[(t,m) for m in (3,5) for t in FOCUS]
    sizes=[181-t if scope=='All' else 71 for t,m in cols]
    lines=[r'''\setlength{\tabcolsep}{1pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l*{8}{r}@{}}
\toprule
Method & \multicolumn{4}{c}{FF3} & \multicolumn{4}{c}{FF5}\\
\cmidrule(lr){2-5}\cmidrule(l){6-9}''']
    lines.append(' & '.join(['$T$ (months)']+[str(t) for t,m in cols])+r'\\')
    lines.append(' & '.join(['Windows']+list(map(str,sizes)))+r'\\')
    lines.append(r'\midrule')
    for i,(k,name) in enumerate(methods.items()):
        if i in (6,16):lines.append(r'\midrule')
        row=[name]
        for (t,m),n in zip(cols,sizes):
            block=rates.loc[(scope,t,m),:]
            a=block.loc[k]
            z=int(a.rejections)
            assert a.windows==n and abs(a.rate_percent-100*z/n)<1e-8
            if counts:
                v=rf'{100*z/n:.1f} ({z})'
            else:
                v=str((Decimal(100*z)/Decimal(n)).quantize(Decimal('0.01'),rounding=ROUND_HALF_UP))
            assert set(block.index)==set(ORDER) and block.windows.eq(n).all()
            bold=z==block.rejections.max()
            row.append(r'\textbf{'+v+'}' if bold else v)
        lines.append(' & '.join(row)+r'\\')
    lines.append(r'''\bottomrule
\end{tabular*}
\par\smallskip''')
    return '\n'.join(lines)

def ratebody(scope='All'):
    return matrix(scope,True)+r"""
\begin{minipage}{\linewidth}\textit{Note.} Entries give rejection rates in percent at the $5\%$ level, with rejection counts in parentheses. Bold marks the highest rate across all 18 methods in each column, including ties. The last two rows report additional comparisons.\end{minipage}"""

def rolling_body():
    return r'''\linespread{1.0}\selectfont
\renewcommand{\arraystretch}{1.35}
'''+matrix()+r"""
\begin{minipage}{\linewidth}\textit{Notes.} Each window ends one month before the evaluation date. For $T=80,90,100$ and $110$, evaluations begin in March 2016, January 2017, November 2017 and September 2018, respectively, and end in July 2024. Bold marks the highest rate across all 18 methods in each column, including ties. The last two rows report additional comparisons.\end{minipage}"""
def rolling_table():
    return r'''\begin{table}[!htbp]
\centering
\caption{Rolling rejection rates (\%) for tests of zero alphas at the $5\%$ level.}\label{tab:rolling}
'''+rolling_body()+'\n'+r'\end{table}'

def title(head,number):
    return r'''{\color{teal}\small\bfseries ALPHA TESTS\quad /\quad '''+number+r'''\hfill ZHAO AND FENG}\par\vspace{5pt}{\color{ink}\hrule}\vspace{13pt}
{\fontsize{19}{22}\selectfont\bfseries\color{ink} '''+head+r'''}\par\medskip
'''

def month_pages():
    out=[]
    for t in FOCUS:
        out.append(r'\newpage'+'\n'+title(r'Monthly \textit{p}-values for '+str(t)+'-month windows',str(181-t)+' ROLLING WINDOWS'))
        out.append(r"""Each $p$-value uses the preceding """+str(t)+r""" monthly returns. Dashed lines mark $p=0.05$. A colored strip below each panel identifies the months of rejection.\par\smallskip""")
        for m in (3,5):
            name='Three-factor model (FF3)' if m==3 else 'Five-factor model (FF5)'
            out.append(r'{\color{ink}\bfseries '+name+r'}\par\smallskip')
            out.append(r'{\centering\includegraphics[height=.369\textheight]{../monthly_F'+str(m)+'_T'+str(t)+r'.pdf}\par}\medskip')
    return '\n'.join(out)
def opening():
    return title('Rejection rates by window length','TABLE 4')+r"""
We test whether all 100 US portfolio alphas are zero under the Fama--French three- and five-factor models (FF3 and FF5). The sample covers July 2009 through June 2024. All tests use the same 1,999 sign draws per fit at the $5\%$ level. The weights for $L^{\mathrm{SM}}_{2,4,6,\infty}$ are $(0.40,0.25,0.25,0.10)$.\par\medskip
\begingroup
"""+rolling_body()+r"""
\endgroup
\par\bigskip
{\large\color{ink}\bfseries Individual and combined tests}\par\smallskip
Among the individual spatial median tests, $L^{\mathrm{SM}}_4$ has the highest rejection rate at every window length under both specifications. The gap between $L^{\mathrm{SM}}_4$ and either $L^{\mathrm{SM}}_2$ or $L^{\mathrm{SM}}_\infty$ is particularly large in the longer windows. Across all tests, $L^{\mathrm{SM}}_{2,4,6,\infty}$ ranks first or second in rejection frequency at every window length under FF3 and at all but the shortest window length under FF5.
""" +month_pages()+r"""
\newpage
"""

def cross_section():
    return r"""\newpage
"""+title('Full-sample residuals and pricing errors','PORTFOLIO DIAGNOSTICS')+r"""
{\large\color{ink}\bfseries Residual kurtosis}\par\smallskip
Each bar counts portfolios in a $p$-value interval of width 0.05. The first bar includes every $p$-value at or below 0.05. We obtain upper-tail $p$-values for residual kurtosis from 99,999 draws of independent Gaussian errors conditional on the observed factors for each model.\par\smallskip
{\centering\includegraphics[width=.995\linewidth]{../residual_kurtosis.pdf}\par}\medskip
The concentration of small $p$-values indicates excess kurtosis in the residuals of many portfolios under both models. The $p$-values refer to individual portfolios and are unadjusted for multiple testing.
\par\bigskip
{\large\color{ink}\bfseries Studentized pricing errors}\par\smallskip
{\centering\includegraphics[width=.94\linewidth]{../alpha_scores.png}\par}\medskip
Firm size increases down the rows and the book-to-market ratio increases across columns. In both models, the circled portfolio in the smallest size decile and the ninth book-to-market decile has the largest studentized alpha in absolute value. It accounts for a much larger share of the sum of sixth powers than of the sum of squares.
"""

def standalone():
    from empirical_text import all_dates,matched
    return r"""\RequirePackage{fix-cm}
\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\renewcommand{\rmdefault}{ptm}
\usepackage[a4paper,margin=.78in]{geometry}
\usepackage{amsmath,bm,booktabs,microtype,xcolor,graphicx}
\definecolor{ink}{HTML}{163550}
\definecolor{teal}{HTML}{007168}
\setlength{\parindent}{0pt}
\pagestyle{empty}
\renewcommand{\arraystretch}{1.40}
\begin{document}
""" +opening()+title('Rejection counts and rates','ALL WINDOWS')+r"""
For 100 US portfolios, we test the joint restriction of zero alphas in the three-factor (FF3) and five-factor (FF5) models. Each window advances one month. The first window starts in July 2009 and the last one ends in June 2024 for each length.\par\medskip
"""+ratebody()+r"""
\par\bigskip
{\large\color{ink}\bfseries The contribution of the higher-order tests}\par\smallskip
""" + all_dates + r"""
\par\bigskip
{\large\color{ink}\bfseries Comparing the tests}\par\smallskip
Each fit uses the same 1,999 sign draws for all 18 tests. We reject when the bootstrap $p$-value is at most 0.05. $L^{\mathrm{SM}}_{2,4,6,\infty}$ assigns weights $(0.40,0.25,0.25,0.10)$ on $L^{\mathrm{SM}}_2$, $L^{\mathrm{SM}}_4$, $L^{\mathrm{SM}}_6$ and $L^{\mathrm{SM}}_\infty$. $L^{\mathrm{SM}}_{2,\infty}$ gives equal weight to $L^{\mathrm{SM}}_2$ and $L^{\mathrm{SM}}_\infty$.
\newpage
"""+title('Windows with the same end dates','COMMON END DATES')+r"""
The series for shorter windows include earlier evaluation dates. To compare the four lengths at the same 71 dates, we keep only windows ending from August 2018 through June 2024. This removes the earliest 30, 20 and 10 windows from the 80-, 90- and 100-month series. The 110-month series is unchanged.\par\medskip
"""+ratebody(scope='Matched')+r"""
\par\bigskip
{\large\color{ink}\bfseries Rejection rates at common end dates}\par\smallskip
When the windows have the same end dates, $L^{\mathrm{SM}}_{2,4,6,\infty}$ continues to rank first or second among all tests under FF3 at every window length. The same result holds under FF5 for all but the shortest windows.
\par\medskip
""" + matched + r"""
\par\bigskip
{\large\color{ink}\bfseries Interpreting the comparison}\par\smallskip
Holding the end date fixed, a longer window adds earlier returns to the sample. Comparing the tests at common end dates allows us to assess whether the ranking of their rejection rates reflects differences in the periods under consideration.
\newpage
""" + title('Full-sample tests of zero alphas','TABLE 3')+r"""
For each factor model we test whether all 100 portfolio alphas are zero. The wild bootstrap uses 9,999 draws for each model.\par\bigskip
\begingroup\centering
""" + body() + r"""
\par\endgroup
\bigskip
{\large\color{ink}\bfseries Full-sample results}\par\smallskip
The spatial median tests reject the joint hypothesis of zero alphas under both models. The fourth- and sixth-power tests yield smaller $p$-values than either the quadratic or the supremum test. The four-test combination also yields a smaller $p$-value than the combination of $L^{\mathrm{SM}}_2$ and $L^{\mathrm{SM}}_\infty$.
\par\bigskip
{\large\color{ink}\bfseries Rolling windows}\par\smallskip
To examine how the evidence against the two models varies over time, we advance each window by one month. Table 4 reports the frequency of rejection at four window lengths using 1,999 bootstrap draws per window.
"""+cross_section()+r"""
\end{document}
"""
if __name__=='__main__':
    out=root.parent/'diagnostics'
    out.mkdir(exist_ok=True)
    (out/'Empirical_results_v50.tex').write_text(standalone())
    doc=(root.parent/'ET_SpatialMedian_Alpha_v50.tex').read_text()
    for a in [article_table(),rolling_table()]:
        if a not in doc:raise ValueError('Regenerated table differs from the manuscript.')
    print('Verified 36 full-sample p-values and 144 rolling frequency cells in the article.')
