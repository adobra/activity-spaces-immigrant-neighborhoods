"""fig_sources_rev32.py - Fig 7: sources of exposure to the foreign-born, by tract type and income quartile.

Adapts the decomposition display of Zhang and Cheng (2025, Demography 62(4), Fig 6):
within-, between-, outward- and inward-community exposure by community type and income,
here for King County tracts (enclave, mixed, native) and exposure to the foreign-born.
A bottom row adds the departures of trips out and visitors in from the gravity benchmark.

Inputs (tract-level aggregates, never device-level data):
  EXPOSURE   tract_exposure_measures.csv  (columns tract10, group, income_q, dec_within,
             dec_out, dec_in, comp_out, comp_in)
  BENCH      benchmarks_by_tract_rev8.csv (columns tract10, gravity_out, gravity_in)
Usage: python3 fig_sources_rev32.py EXPOSURE BENCH OUTDIR
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats

EXPOSURE, BENCH, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)

# Manuscript palette and inks (same as the other figures)
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig
COL, EDGE = plosfig.COL, plosfig.EDGE
NAME = {'enclave': 'Enclave', 'mixed': 'Mixed', 'native': 'Native'}
TYPES = ['enclave', 'mixed', 'native']
QS = ['Q1', 'Q2', 'Q3', 'Q4']
DX = {'enclave': -0.22, 'mixed': 0.0, 'native': 0.22}

# PLOS: Arial (Liberation Sans is metric-compatible), 8-12 pt
plt.rcParams.update({
    'font.family': 'Liberation Sans', 'font.size': 8, 'axes.titlesize': 8.5,
    'axes.labelsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.linewidth': 0.6,
    'axes.edgecolor': AXIS, 'xtick.color': INK2, 'ytick.color': INK2,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5,
    'ytick.major.size': 2.5, 'axes.labelcolor': INK2, 'text.color': INK,
})

t = pd.read_csv(EXPOSURE, dtype={'tract10': str})
b = pd.read_csv(BENCH, dtype={'tract10': str})[['tract10', 'gravity_out', 'gravity_in']]
d = t.merge(b, on='tract10', how='inner', validate='one_to_one')
assert len(d) == len(t) == 397, len(d)

d['within'] = 100 * d.dec_within
d['outward'] = 100 * d.dec_out
d['inward'] = 100 * d.dec_in
d['between'] = d.outward + d.inward
d['dep_out'] = 100 * (d.comp_out - d.gravity_out)
d['dep_in'] = 100 * (d.comp_in - d.gravity_in)


def mean_ci(x):
    x = np.asarray(x, float)
    n = len(x)
    m = x.mean()
    h = stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return n, m, m - h, m + h


summ = {}
for v in ['within', 'between', 'outward', 'inward', 'dep_out', 'dep_in']:
    for g in TYPES:
        for q in QS:
            summ[v, g, q] = mean_ci(d.loc[(d.group == g) & (d.income_q == q), v])

# Check against the published means over tracts of each type (Table of sources of exposure)
type_means = d.groupby('group')[['within', 'outward', 'inward']].mean().round(1)
assert type_means.loc['enclave'].tolist() == [10.3, 10.8, 9.2], type_means
assert type_means.loc['native'].tolist() == [3.1, 7.7, 5.5], type_means

PANELS = [
    ('within', 'A', 'Within the home tract'),
    ('between', 'B', 'Between tracts (C + D)'),
    ('outward', 'C', 'Trips out (outward)'),
    ('inward', 'D', 'Visitors in (inward)'),
    ('dep_out', 'E', 'Trips out, relative to the gravity benchmark'),
    ('dep_in', 'F', 'Visitors in, relative to the gravity benchmark'),
]

fig, axes = plt.subplots(3, 2, figsize=(6.5, 6.7), sharex=True,
                         gridspec_kw={'height_ratios': [1, 1, 1.15], 'hspace': 0.42, 'wspace': 0.2})
for ax, (v, letter, title) in zip(axes.flat, PANELS):
    dep = v.startswith('dep')
    for i, q in enumerate(QS):
        for g in TYPES:
            n, m, lo, hi = summ[v, g, q]
            x = i + DX[g]
            ax.plot([x, x], [lo, hi], color=COL[g], lw=1.3, solid_capstyle='butt', zorder=2)
            if n < 10:   # few tracts: open circle
                ax.plot(x, m, 'o', ms=4.6, mfc='white', mec=COL[g], mew=1.2, zorder=3)
            else:
                ax.plot(x, m, 'o', ms=4.6, color=COL[g], mec=EDGE[g], mew=0.6, zorder=3)
    ax.set_xlim(-0.5, 3.5)
    ax.set_xticks(range(4))
    ax.set_xticklabels(QS)
    ax.tick_params(axis='x', labelbottom=True)
    ax.grid(axis='y', color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)
    if dep:
        ax.set_ylim(-9.5, 4.5)
        ax.set_yticks(range(-8, 5, 2))
        ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    else:
        ax.set_ylim(0, 25)
        ax.set_yticks(range(0, 26, 5))
    ax.text(-0.13, 1.06, letter, transform=ax.transAxes, fontsize=10.5, fontweight='bold',
            color=INK, ha='left', va='bottom')
    ax.text(0.0, 1.06, title, transform=ax.transAxes, fontsize=8.5, color=INK,
            ha='left', va='bottom')

axes[0, 0].set_ylabel('Contribution to exposure\n(percentage points)')
axes[1, 0].set_ylabel('Contribution to exposure\n(percentage points)')
axes[2, 0].set_ylabel('Observed minus gravity benchmark\n(percentage points)')
NCELL = {q: '  '.join(str(summ['within', g, q][0]) for g in TYPES) for q in QS}
for ax in axes[2]:
    ax.set_xticklabels(['%s\n%s' % (q, NCELL[q]) for q in QS])
    ax.set_xlabel('Income quartile of the tract (Q1 lowest, Q4 highest)')
    ax.text(0.02, 0.97, 'More foreign-born than predicted', transform=ax.transAxes,
            fontsize=8, color=INK2, ha='left', va='top')
    ax.text(0.98, 0.03, 'Less foreign-born than predicted', transform=ax.transAxes,
            fontsize=8, color=INK2, ha='right', va='bottom')

handles = [Line2D([], [], marker='o', ls='', ms=5.5, color=COL[g], mec=EDGE[g], mew=0.6,
                  label=NAME[g] + ' tracts') for g in TYPES]
fig.legend(handles=handles, loc='upper center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0),
           handletextpad=0.3, columnspacing=2.4)
# Direct labels to the right of the Q3 points of panel A (text ink; position identifies the series)
for g in TYPES:
    n, m, lo, hi = summ['within', g, 'Q3']
    axes[0, 0].text(2 + DX[g] + 0.08, m, NAME[g], ha='left', va='center', fontsize=8, color=INK2)
fig.subplots_adjust(left=0.12, right=0.985, top=0.915, bottom=0.095)

plosfig.finish(fig, OUT, 'fig_sources')

# Cell summaries printed for checking (not saved: they are derived from the mobility data)
rows = []
for (v, g, q), (n, m, lo, hi) in summ.items():
    rows.append((v, g, q, n, round(m, 2), round(lo, 2), round(hi, 2)))
print(pd.DataFrame(rows, columns=['measure', 'type', 'quartile', 'n', 'mean', 'lo', 'hi']).to_string(index=False))
