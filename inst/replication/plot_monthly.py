"""Draw monthly p-value paths and contiguous 5% rejection runs for both models.

Run python plot_monthly.py from replication/ after empirical.py. Each evaluation
is dated one month after the final observed monthly return in its window.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import fontManager

ROOT = Path(__file__).resolve().parent
LENGTHS = (80, 90, 100, 110)
TESTS = ['SM_L2', 'SM_L4', 'SM_L6', 'SM_Linf', 'SM_L2inf', 'SM_L246inf']
LABELS = [r'$L^{\mathrm{SM}}_2$', r'$L^{\mathrm{SM}}_4$', r'$L^{\mathrm{SM}}_6$', r'$L^{\mathrm{SM}}_\infty$',
          r'$L^{\mathrm{SM}}_{2,\infty}$', r'$L^{\mathrm{SM}}_{2,4,6,\infty}$']
COLORS = ['#1163AE', '#CB4A0A', '#00795A', '#A03E88', '#C27B00', '#202E49']
FONT = next(name for name in ['Liberation Sans', 'Arial', 'DejaVu Sans']
            if name in {f.name for f in fontManager.ttflist})
STYLE = {'font.family': FONT, 'mathtext.fontset': 'custom', 'mathtext.rm': FONT,
         'mathtext.it': FONT + ':italic', 'mathtext.bf': FONT + ':bold',
         'mathtext.cal': FONT, 'text.color': '#182736', 'pdf.fonttype': 42,
         'path.simplify': False, 'lines.solid_capstyle': 'round',
         'lines.solid_joinstyle': 'round', 'lines.scale_dashes': True}


def source_data():
    src = pd.read_csv(ROOT / 'window_pvalues.csv')
    tab = src[src['T'].isin(LENGTHS)][['T','p','start','end','B']+TESTS].copy()
    tab = tab.sort_values(['T','p','end']).reset_index(drop=True)
    tab = tab.rename(columns={'p': 'factors'})
    tab['start_month'] = pd.PeriodIndex(tab.pop('start').astype(str), freq='M')
    tab['end_month'] = pd.PeriodIndex(tab.pop('end').astype(str), freq='M')
    tab.insert(0, 'eval_month', tab.end_month + 1)
    tab = tab[['eval_month','start_month','end_month','T','factors','B']+TESTS]
    assert len(tab) == 688 and (tab.B == 1999).all()
    assert (tab.start_month + tab['T'] == tab.eval_month).all()
    pv = tab[TESTS].to_numpy()
    assert np.isfinite(pv).all() and (pv > 0).all() and (pv <= 1).all()
    assert np.allclose(pv*2000, np.rint(pv*2000), atol=1.e-10, rtol=0)
    return tab


@matplotlib.rc_context(STYLE)
def draw(data, out, ymax):
    # Canvas dimensions in points. The rejection strip spans each whole month,
    # and the monthly p-value is plotted at the midpoint of its cell.
    fig = plt.figure(figsize=(15, 11), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0,1080), ylim=(0,792))
    ax.set_axis_off()
    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x,y), w,h, facecolor=color, edgecolor='none'))
    def text(x,y,value,size,**kw):
        ax.text(x,y,value,fontsize=size,ha=kw.pop('ha','center'),va='center',**kw)
    dates = pd.PeriodIndex(data.eval_month)
    n = len(dates)
    jan = np.flatnonzero(dates.month == 1)
    ticks = jan
    ytick = np.linspace(0, ymax, int(round(ymax/.2))+1)
    for k, (key,label,color) in enumerate(zip(TESTS,LABELS,COLORS)):
        row,col = divmod(k,2)
        x0 = 76 + 513*col
        top = 752 - 243*row
        base = top - 179
        step = 476 / n
        x = x0 + (np.arange(n) + .5)*step
        y = lambda v: base + 179*v/ymax
        box(x0,top,476,35,'#EAF0F5')
        text(x0+238,top+18,label,22.32)
        ax.vlines(x[ticks],base,top,color='#DFE6EE',lw=.75)
        ax.hlines(y(ytick),x0,x0+476,color='#CED7E0',lw=.8625)
        ax.add_patch(Rectangle((x0,base),476,179,facecolor='none',
                               edgecolor='#97A6B4',lw=.8625,zorder=2))
        ax.plot([x0,x0+476],[y(.05)]*2,color='#364552',lw=1.35,
                linestyle=(0,(5,3)),dash_capstyle='butt')
        pv = data[key].to_numpy()
        ax.plot(x,y(pv),color=color,lw=1.875,zorder=3)
        if col == 0:
            for z in ytick:
                text(x0-9,y(z),f'{z:.1f}',17.28,ha='right')
            text(13,base+89.5,r'$p$-value',18.96,rotation=90)
        hit = pv <= .05
        edges = np.diff(np.r_[0,hit.astype(int),0])
        starts, ends = np.flatnonzero(edges==1), np.flatnonzero(edges==-1)
        assert (ends-starts).sum() == hit.sum()
        box(x0,base-13,476,7,'#E8EDF2')
        for i,j in zip(starts,ends):
            box(x0+i*step,base-13,(j-i)*step,7,color)
        if row == 2:
            for i in ticks:
                text(x[i],base-32,str(dates[i].year),17.64)
    text(570,18,'Evaluation month',19.44)
    fig.savefig(out,format='pdf',metadata={'CreationDate':None,'ModDate':None,
                                           'Creator':'Monthly alpha tests'})
    plt.close(fig)


def main():
    tab = source_data()
    ymax = .8 if tab[TESTS].to_numpy().max() <= .8 else 1.
    for t in LENGTHS:
        expected = pd.period_range(pd.Period('2009-07',freq='M') + t,'2024-07',freq='M')
        for factors in (3,5):
            data = tab[(tab['T']==t) & (tab.factors==factors)]
            assert pd.PeriodIndex(data.eval_month).equals(expected)
            draw(data, ROOT.parent / f'monthly_F{factors}_T{t}.pdf', ymax)
            print(t, factors, expected[0], expected[-1], len(data),
                  (data[TESTS]<=.05).sum().tolist())
    tab.to_csv(ROOT/'monthly_plot_data.csv', index=False, float_format='%.4f')


if __name__ == '__main__':
    main()
