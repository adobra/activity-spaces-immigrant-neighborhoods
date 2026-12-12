"""fig_exposure_rev11.py - exposure to the foreign-born by measure and benchmark (main text).

A: the county gap between the isolation of foreign-born residents and the exposure of native-born residents, and the
   difference between enclave and native tracts, for residence, the activity space, and every benchmark for time away
   from home (the benchmark dependence, in one display).
B: distributions across tracts, by type, of the foreign-born share where residents live, under the gravity benchmark,
   and away from home (density curves with medians, after Zhang and Cheng's Fig 2).
Inputs are tract-level aggregates: tract_exposure_measures.csv, benchmarks_by_tract_rev8.csv, bootstrap_refit_cpt60.csv.
Run: python3 fig_exposure_rev11.py PROJECT_DIR OUT_DIR
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

PROJ, OUT = sys.argv[1:3]
plosfig.style()
INK, INK2, GRID, AXIS, COL = plosfig.INK, plosfig.INK2, plosfig.GRID, plosfig.AXIS, plosfig.COL
A = os.path.join(PROJ, 'Analysis')
t = pd.read_csv(os.path.join(A, 'exposure', 'tract_exposure_measures.csv'), dtype={'tract10': str})
b = pd.read_csv(os.path.join(A, 'sensitivity', 'benchmarks_by_tract_rev8.csv'), dtype={'tract10': str})
d = t.merge(b, on='tract10', how='inner', validate='one_to_one')
assert len(d) == 397
boot = pd.read_csv(os.path.join(A, 'sensitivity', 'bootstrap_refit_cpt60.csv'), index_col=0)
f, n = d.fb, d['pop'] - d.fb


def gap(v):
    return 100 * ((f * d[v]).sum() / f.sum() - (n * d[v]).sum() / n.sum())


def en(v):
    return 100 * (d.loc[d.group == 'enclave', v].mean() - d.loc[d.group == 'native', v].mean())


# rows: (label, column, kind)  kind: obs = observed measure, fit = fitted benchmark, fix = fixed exponent
ROWS = [('Residence', 'res', 'obs'),
        ('Activity space, all time', 'act', 'obs'),
        ('Activity space, away from home', 'away', 'obs'),
        ('Away from home, Advan data', 'np_away', 'obs'),
        ('Gravity: distance, population, jobs', 'gravity_out', 'fit'),
        ('Gravity: distance and population', 'gravity_nojobs_out', 'fit'),
        ('Gravity: distance only', 'gravity_distance_out', 'fit'),
        ('Inverse distance, exponent 0.5', 'invdist_0.5_out', 'fix'),
        ('Inverse distance, exponent 1', 'invdist_1.0_out', 'fix'),
        ('Inverse distance, exponent 1.5', 'invdist_1.5_out', 'fix'),
        ('Inverse distance, exponent 2', 'invdist_2.0_out', 'fix'),
        ('Inverse distance, exponent 3', 'invdist_3.0_out', 'fix')]
vals = pd.DataFrame([(lab, gap(c), en(c), k) for lab, c, k in ROWS], columns=['label', 'gap', 'en', 'kind'])
CF = os.environ.get('CF_JSON')
if CF:   # margin-preserving counterfactual (p2_counterfactual.py): observed margins, distance decay, no association
    cf = json.load(open(CF))['counterfactual_types']
    row = pd.DataFrame([('Observed margins, no association', cf['gap'], cf['EN'], 'fit')], columns=vals.columns)
    vals = pd.concat([vals.iloc[:7], row, vals.iloc[7:]], ignore_index=True)
assert abs(vals.gap[2] - 1.86) < 0.005 and abs(vals.gap[4] - 1.41) < 0.005 and abs(vals.en[2] - 7.46) < 0.01

fig = plt.figure(figsize=(6.5, 6.4))
# ---- A: the gap ladder -----------------------------------------------------------------------------------------------
ypos = np.array([12.6, 11.6, 10.6, 9.6, 8.0, 7.0, 6.0, 5.0, 3.4, 2.4, 1.4, 0.4, -0.6])[:len(vals)] if len(vals) == 13 else np.array([11.6, 10.6, 9.6, 8.6, 7.0, 6.0, 5.0, 3.4, 2.4, 1.4, 0.4, -0.6])
axes = [fig.add_axes([0.365, 0.475, 0.285, 0.44]), fig.add_axes([0.695, 0.475, 0.285, 0.44])]
obs_iv = {'gap': (100 * boot.loc['away_gap', 'lo'], 100 * boot.loc['away_gap', 'hi']),
          'en': (100 * boot.loc['away_EN', 'lo'], 100 * boot.loc['away_EN', 'hi'])}
for ax, col, xmax, xlab in ((axes[0], 'gap', 8, 'County gap, foreign-born minus native-born\nresidents (percentage points)'),
                            (axes[1], 'en', 30, 'Enclave minus native tracts\n(percentage points)')):
    lo, hi = obs_iv[col]
    ax.axvspan(lo, hi, color='#dcdcdc', zorder=0, lw=0)
    ax.axvline(vals[col][2], color=INK2, lw=0.8, ls=(0, (3, 2)), zorder=1)
    for i, r in vals.iterrows():
        y = ypos[i]
        if r.kind == 'obs':
            ax.plot(r[col], y, 'o', ms=5.6, color=INK, mec='white', mew=0.6, zorder=3)
        elif r.kind == 'fit':
            ax.plot(r[col], y, 'o', ms=5.6, mfc='white', mec=INK, mew=1.3, zorder=3)
        else:
            ax.plot(r[col], y, 'o', ms=5.0, mfc='white', mec='#8c8c8c', mew=1.1, zorder=3)
        ax.plot([0, r[col]], [y, y], color='#d8d8d8', lw=0.8, zorder=2)
    ax.set_xlim(0, xmax)
    ax.set_ylim(-1.2, 13.2 if len(vals) == 13 else 12.2)
    ax.set_yticks([])
    ax.set_xlabel(xlab)
    ax.grid(axis='x', color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ('top', 'right', 'left'):
        ax.spines[sp].set_visible(False)
for i, r in vals.iterrows():
    fig.text(0.355, axes[0].transData.transform((0, ypos[i]))[1] / fig.dpi / fig.get_size_inches()[1], r.label,
             ha='right', va='center', color=INK if r.kind == 'obs' else INK2)
for yb in (8.6 + 0.8, 5.0 - 0.8):
    pass
def head(y, s):
    fig.text(0.012, axes[0].transData.transform((0, y))[1] / fig.dpi / fig.get_size_inches()[1], s, ha='left',
             va='center', color=INK, fontweight='bold')
TOP = 1.0 if len(vals) == 13 else 0.0
head(12.5 + TOP, 'Observed')
head(7.9 + TOP, 'Fitted benchmarks, away from home')
head(4.3, 'Fixed exponents of distance')
fig.text(0.012, 0.965, 'A', fontsize=11, fontweight='bold', color=INK, va='baseline')
handles = [Line2D([], [], marker='o', ls='', ms=5.6, color=INK, mec='white', label='Observed'),
           Line2D([], [], marker='o', ls='', ms=5.6, mfc='white', mec=INK, mew=1.3, label='Fitted gravity benchmark'),
           Line2D([], [], marker='o', ls='', ms=5.0, mfc='white', mec='#8c8c8c', mew=1.1, label='Fixed exponent'),
           plt.Rectangle((0, 0), 1, 1, color='#dcdcdc', label='Away from home, 95% interval')]
fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.355, 0.995), ncol=2, handletextpad=0.3,
           columnspacing=1.2)

# ---- B: distributions across tracts ----------------------------------------------------------------------------------
fig.text(0.012, 0.355, 'B', fontsize=11, fontweight='bold', color=INK, va='baseline')
specs = [('res', 'Where residents live'), ('gravity_out', 'Gravity benchmark'), ('away', 'Away from home')]
grid = np.linspace(0, 0.65, 400)
dens = {(c, g): gaussian_kde(d.loc[d.group == g, c])(grid) for c, _ in specs for g in plosfig.TYPES}
ymax = max(v.max() for v in dens.values()) * 1.05
for i, (c, title) in enumerate(specs):
    ax = fig.add_axes([0.06 + i * 0.315, 0.085, 0.285, 0.24])
    for g in plosfig.TYPES:
        ax.plot(100 * grid, dens[c, g], color=COL[g], lw=1.4)
        med = d.loc[d.group == g, c].median()
        ax.plot(100 * med, 0, marker='^', ms=6, color=COL[g], clip_on=False, zorder=4)
    ax.set_xlim(0, 65)
    ax.set_ylim(0, ymax)
    ax.set_yticks([])
    ax.set_title(title, loc='left', fontsize=8.5, color=INK, pad=3)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xticklabels(['0%', '20%', '40%', '60%'])
    ax.grid(axis='x', color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ('top', 'right', 'left'):
        ax.spines[sp].set_visible(False)
    if i == 0:
        ax.set_ylabel('Density of tracts')
        for g, x, y in (('native', 20, 0.80), ('mixed', 22, 0.48), ('enclave', 36, 0.44)):
            ax.text(x, y * ymax, plosfig.NAME[g], color=INK, ha='center', va='bottom')
    if i == 1:
        ax.set_xlabel('Foreign-born share of the surroundings (triangles: medians)')
handles = [Line2D([], [], color=COL[g], lw=1.6, label=plosfig.NAME[g] + ' tracts') for g in plosfig.TYPES]
fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.20, 0.335), ncol=3, columnspacing=1.4)
plosfig.finish(fig, OUT, 'fig_exposure')
print(vals.round(2).to_string())
