"""ame_report_rev11.py - Table 3 (compact, fits the text width) and the coefficient figure for the network regressions.

Run:  python3 ame_report_rev11.py SUMMARIES_CSV OUT_DIR [--scale coef|ratio] [--pairs N] [--censored N] [--controls-sd]
  SUMMARIES_CSV  posterior_summaries.csv from ame_models.R (uses the columns model, key, median, lo, hi)
  OUT_DIR        gets table_ame.tex (the tabular only) and fig_ame_coefficients.pdf / .png
  --scale ratio  label the horizontal axis as multiplicative effects (the outcome is a log time share)
  --pairs, --censored   numbers of tract pairs and censored pairs for the last rows of the table
  --controls-sd  the controls are standardized (panel B title says "per standard deviation")
When SUMMARIES_CSV has rows with key psi_EN (the log odds ratio of within-type to cross-type connections between
enclave and native tracts, from psi_summaries.py), panel A shows them in a last row.
Needs numpy, pandas and matplotlib.
"""
import sys, os, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INK, INK2, AXIS = '#191919', '#666666', '#c2c2c2'
ALONE, FULL = '#7a7a7a', INK
plosfig.style()
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK, 'axes.titlecolor': INK, 'axes.titlesize': 8.5,
                     'axes.titlelocation': 'left', 'legend.frameon': False})

MODELS = [(1, 'Physical'), (2, 'Economic'), (3, 'Social'), (4, 'Control'), (5, 'Enclave'), (6, 'Neighborhood')]
CONTROLS = [('land', 'Land area', 1), ('dens', 'Population density', 1), ('dist', 'Distance', 1),
            ('comm', 'Commuters', 2), ('mhi', 'Median household income', 2), ('transit', 'Transit service', 3)]
PSI = [('psi_EN', 'Enclave and native (\u03c8$_{\\mathrm{EN}}$)'), ('psi_MN', 'Mixed and native (\u03c8$_{\\mathrm{MN}}$)'),
       ('psi_EM', 'Enclave and mixed (\u03c8$_{\\mathrm{EM}}$)')]
TYPES = [('E2N', 'Enclave to native'), ('E2M', 'Enclave to mixed'), ('E2E', 'Enclave to enclave'),
         ('M2N', 'Mixed to native'), ('M2M', 'Mixed to mixed'), ('M2E', 'Mixed to enclave'),
         ('N2M', 'Native to mixed'), ('N2E', 'Native to enclave')]


def load(path):
    S = pd.read_csv(path)
    if 'parameter' in S.columns:                       # drop group means of a and b and raw type coefficients
        S = S[~S.parameter.astype(str).str.startswith(('abar_', 'bbar_')) & ~S.parameter.astype(str).str.contains('_raw')]
    if 'key' not in S.columns:
        S['key'] = S['parameter'].str.replace(r'\.(row|col|dyad|node)$', '', regex=True)
    return S[['model', 'key', 'median', 'lo', 'hi']]


def get(S, m, k):
    r = S[(S.model == m) & (S.key == k)]
    return None if r.empty else r.iloc[0]


def fmt(x):
    return '$%s$' % ('%.2f' % x).replace('-', '-')


def table_tex(S, pairs=None, censored=None, rho=True):
    """Compact tabular: estimate on one line, interval below it in a smaller font."""
    L = [r'\begin{tabular}{|l|c|c|c|c|c|c|}', r'\hline',
         ' & ' + ' & '.join(r'\textbf{(%d)}' % m for m, _ in MODELS) + r' \\',
         ' & ' + ' & '.join(r'\textbf{%s}' % n for _, n in MODELS) + r' \\ \thickhline']

    def row(label, key, star=True):
        est, ci = [], []
        for m, _ in MODELS:
            r = get(S, m, key)
            if r is None:
                est.append(''); ci.append(''); continue
            s = r'\textsuperscript{***}' if star and (r.lo > 0 or r.hi < 0) else ''
            est.append(fmt(r['median']) + s)
            ci.append(r'{\scriptsize (%s, %s)}' % (fmt(r.lo), fmt(r.hi)))
        L.append(label + ' & ' + ' & '.join(est) + r' \\')
        L.append(' & ' + ' & '.join(ci) + r' \\ \hline')

    L.append(r'\multicolumn{7}{|l|}{\textit{Destination tract and tract pair}} \\ \hline')
    for k, lab, _ in CONTROLS:
        row(lab, k)
    L.append(r'\multicolumn{7}{|l|}{\textit{Type of tract pair, contrast with native to native (N2N)}} \\ \hline')
    for k, lab in TYPES:
        row('%s (%s)' % (lab, k), k)
    if rho and (S.key == 'rho').any():
        row(r'Dyadic correlation ($\rho$)', 'rho', star=False)
    if pairs is not None:
        L.append('Tract pairs & ' + ' & '.join(['{:,}'.format(pairs)] * 6) + r' \\ \hline')
    if censored is not None:
        L.append('Censored pairs & ' + ' & '.join(['{:,}'.format(censored)] * 6) + r' \\ \hline')
    L.append(r'\end{tabular}')
    return '\n'.join(L) + '\n'


def coef_figure(S, out_base, scale='coef', controls_sd=False):
    W, H = 6.5, 4.0
    fig = plt.figure(figsize=(W, H))
    # label column, plot, label column, plot (fractions of the width); rows share one vertical layout
    axA = fig.add_axes([0.26, 0.15, 0.225, 0.67])
    axB = fig.add_axes([0.745, 0.15, 0.24, 0.67])
    panels = [
        (axA, [(k, '%s (%s)' % (lab, k), 5) for k, lab in TYPES] +
         [(k, lab, 5) for k, lab in PSI if get(S, 6, k) is not None],
         'Type of tract pair, relative to N2N', 0.005),
        (axB, [(k, lab, m) for k, lab, m in CONTROLS],
         'Controls' + (', per standard deviation' if controls_sd else ''), 0.535),
    ]
    for p, (ax, rows, title, xl) in enumerate(panels):
        n = len(rows)
        lo_all, hi_all = [], []
        for i, (k, lab, m_alone) in enumerate(rows):
            y = n - 1 - i
            for m, dy, col, filled in ((m_alone, 0.17, ALONE, False), (6, -0.17, FULL, True)):
                r = get(S, m, k)
                if r is None:
                    continue
                ax.plot([r.lo, r.hi], [y + dy] * 2, color=col, lw=1.3, solid_capstyle='round', zorder=2)
                ax.plot(r['median'], y + dy, 'o', ms=4.6, mew=1.2, mec=col, mfc=col if filled else 'white', zorder=3)
                lo_all.append(r.lo); hi_all.append(r.hi)
        if p == 0:                                    # thin rules between origins: enclave, mixed, native
            npsi = n - len(TYPES)
            for yb in (n - 3.5, n - 6.5) + ((npsi - 0.5,) if npsi else ()):
                ax.axhline(yb, color='#e7e7e7' if yb > npsi - 0.5 else AXIS, lw=0.6, zorder=0)
        ax.axvline(0, color=AXIS, lw=0.9, zorder=1)
        ax.set_yticks(range(n))
        ax.set_yticklabels([lab for _, lab, _ in rows][::-1])
        ax.set_ylim(-0.6, n - 0.4)
        ax.tick_params(axis='y', length=0, pad=4)
        ax.tick_params(axis='x', length=2.5, width=0.6)
        for s in ('top', 'right', 'left'):
            ax.spines[s].set_visible(False)
        lo, hi = min(lo_all + [0]), max(hi_all + [0])
        pad = 0.08 * (hi - lo)
        ax.set_xlim(lo - pad, hi + pad)
        if scale == 'ratio':
            width = (hi + pad) - (lo - pad)
            cand = ((0.1, 0.3, 1, 3, 10) if width > 3.6 else (0.5, 1, 2, 5, 10) if width > 2.2
                    else (0.25, 0.5, 1, 2, 4, 8))
            ticks = [t for t in cand if lo - pad <= np.log(t) <= hi + pad]
            ax.set_xticks(np.log(ticks))
            ax.set_xticklabels([('×%g' % t) for t in ticks])
            ax.set_xlabel('Ratio of relational strengths\n(odds ratio for \u03c8, log scale)' if p == 0 and n > len(TYPES)
                          else 'Ratio of relational strengths\n(log scale)')
        else:
            ax.set_xlabel('Coefficient')
        ax.grid(axis='x', color='#efefef', lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        fig.text(xl, 0.855, 'AB'[p], fontsize=11, fontweight='bold', color=INK, ha='left', va='baseline')
        fig.text(xl + 0.028, 0.855, title, fontsize=8.5, color=INK, ha='left', va='baseline')
    handles = [Line2D([0], [0], marker='o', color=ALONE, mfc='white', mew=1.2, ms=4.6, lw=1.3,
                      label='Fitted alone (model (5) in A, models (1)\u2013(3) in B)'),
               Line2D([0], [0], marker='o', color=FULL, mfc=FULL, mew=1.2, ms=4.6, lw=1.3,
                      label='All variables together (model (6))')]
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.0, 1.0), ncol=1, fontsize=8,
               handlelength=2.2, columnspacing=2.0, borderaxespad=0.3, labelcolor=INK)
    plosfig.finish(fig, os.path.dirname(out_base), os.path.basename(out_base))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('summaries'); ap.add_argument('out')
    ap.add_argument('--scale', default='coef', choices=['coef', 'ratio'])
    ap.add_argument('--pairs', type=int); ap.add_argument('--censored', type=int)
    ap.add_argument('--controls-sd', action='store_true')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    S = load(a.summaries)
    open(os.path.join(a.out, 'table_ame.tex'), 'w').write(table_tex(S, a.pairs, a.censored))
    coef_figure(S, os.path.join(a.out, 'fig_ame_coefficients'), a.scale, a.controls_sd)
    print('wrote', os.path.join(a.out, 'table_ame.tex'), 'and fig_ame_coefficients.pdf/.png')
