"""figs_rev40.py - Figs 3, 4, and 6 of the main text (revision 33: the network regression shown by posterior means).

Fig 4 (fig_ame_coefficients): A, contrasts of the types of tract pairs with native-to-native pairs and the log odds ratios
  of the network regression, without controls (model 5) and with all controls (model 6), as ratios of typical relational
  strengths. B, the odds ratio of enclave and native tracts as controls are added, in the network regression (S1 Table D)
  and the gravity models of both mobility sources (S2 Table A), with the spatial-bootstrap interval of the gravity model
  with the distance spline (S2 Table Q).
Fig 5 (fig_exposure): A, the county gap by measure, observed and under every benchmark, with the spatial-bootstrap interval
  of the observed gap away from home. B, the excess of the observed gap over each fitted benchmark, with spatial-bootstrap
  intervals where they exist. C, distributions across tracts of the foreign-born share of residents' surroundings.
Fig 7 (fig_trips_and_visitors): A, observed time away from home in each type of tract relative to the gravity benchmarks
  with and without jobs. B, departures of the trips out of enclave and native tracts under every benchmark.

Inputs are tract-level and model-level aggregates only (no device data):
  PROJECT/Analysis/exposure/tract_exposure_measures.csv, PROJECT/Analysis/sensitivity/benchmarks_by_tract_rev8.csv,
  PROJECT/Analysis/sensitivity/robustness_rev8.json, PROJECT/Analysis/sensitivity/ppml_gravity_rev8.csv,
  PROJECT/Analysis/ame/posterior_summaries_py.csv, posterior_draws_py.csv.gz, rev12/posterior_summaries_rev12.csv,
  and the spatial block bootstrap and margin-preserving benchmark of the further analyses (out_spatial_boot_K40.json,
  out_counterfactual.json).
Revision 34: spatial-bootstrap intervals from the R bootstrap with refitted gravity models and benchmarks
(PROJECT/Analysis/sensitivity/review5/tract_summary.csv, 40 clusters), and the gravity models of both sources from
table_a_rev34.csv (shares over all destinations, home tract included, in both sources).
Revision 36: the benchmarks of Fig 4A are labeled as in Fig 6B.
Revision 39: the network regression is drawn from the refits that redraw the latent variables of the tracts paired
with themselves (PROJECT/Analysis/diag/draws_rev39.csv.gz, written by code/diag_draws_rev39.py), and the axis of
Fig 3B writes the odds ratio as exp(psi_EN), as the text does.
Revision 40 (review 7): Fig 3B adds the delete-one-cluster jackknife intervals of the adjusted and race-adjusted network
regressions (PROJECT/Analysis/diag/jackknife_means_rev39.csv via jack39.csv) and gives the network regressions their own
marker; Fig 3A labels the odds ratios as such; math text is set in the figure font; the sources are named. Fig 4A
names the fixed exponents as in Fig 6B, and Fig 4C reflects the residential densities at the cut-offs of the tract
types, so that no type's density crosses them. Fig 6B labels its legend as the trips out of each type of tract.
Run: python3 figs_rev40.py PROJECT_DIR FURTHER_DIR OUT_DIR TABLE_A_CSV JACKKNIFE_CSV
  FURTHER_DIR    PROJECT_DIR/Analysis/sensitivity/further_analyses (out_counterfactual.json)
  TABLE_A_CSV    PROJECT_DIR/Analysis/sensitivity/review5/table_a_rev34.csv (review5_table_a.py)
  JACKKNIFE_CSV  PROJECT_DIR/Analysis/diag/summaries/jackknife.csv (network_summaries.py)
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
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
from matplotlib.transforms import blended_transform_factory

PROJ, FURTHER, OUT, TABA, JACK = sys.argv[1:6]
plosfig.style()
plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': plosfig.FAMILY,
                     'mathtext.it': plosfig.FAMILY + ':italic', 'mathtext.bf': plosfig.FAMILY + ':bold'})
plt.rcParams.update({'axes.titlelocation': 'left'})
INK, INK2, GRID, AXIS = plosfig.INK, plosfig.INK2, plosfig.GRID, plosfig.AXIS
COL, FILL, EDGE, NAME, TYPES = plosfig.COL, plosfig.FILL, plosfig.EDGE, plosfig.NAME, plosfig.TYPES
BAND = '#dcdcdc'
A_ = os.path.join(PROJ, 'Analysis')
CF = json.load(open(os.path.join(FURTHER, 'out_counterfactual.json')))
R8 = json.load(open(os.path.join(A_, 'sensitivity', 'robustness_rev8.json')))


RB = pd.read_csv(os.path.join(A_, 'sensitivity', 'review5', 'tract_summary.csv'))
RB = RB[RB.K == 40].set_index('statistic')


def sb_interval(key, scale=1.0):
    return RB.loc[key, 'lo'] * scale, RB.loc[key, 'hi'] * scale


def letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=11, fontweight='bold', color=INK, va='baseline')


def clean(ax, left=True):
    for sp in ('top', 'right') + (('left',) if left else ()):
        ax.spines[sp].set_visible(False)


def rowlabel(ax, y, s, dx=0.015, **kw):
    """A label left of an axes, at data height y (works whatever the scale and limits of the axes)."""
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    kw.setdefault('color', INK)
    return ax.text(-dx, y, s, transform=tr, ha='right', va='center', clip_on=False, **kw)


def rowhead(ax, y, s, x=-0.55):
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    return ax.text(x, y, s, transform=tr, ha='left', va='center', clip_on=False, color=INK, fontweight='bold')


def ratio_axis(axis, ticks):
    axis.set_major_locator(FixedLocator(ticks)); axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(FuncFormatter(lambda v, _: ('%g' % v)))


# ======================================================================================================================
# Fig 4
# ======================================================================================================================
# posterior samples of every fit (900 per fit), Analysis/diag/draws_rev39.csv.gz (diag_draws_rev39.py)
D = pd.read_csv(os.path.join(A_, 'diag', 'draws_rev39.csv.gz'))
W = {r: g.pivot(index='draw', columns='parameter', values='value') for r, g in D.groupby('run')}


def post(run, k):
    """Posterior mean and equal-tailed 95% credible interval."""
    v = W[run][k]
    return v.mean(), v.quantile(0.025), v.quantile(0.975)


def contrast(m, k):
    return post('m%d' % m, 'delta_' + k)


def psi(m, k):
    return post('m%d' % m, k)


assert abs(psi(5, 'psi_EN')[0] - 2.024) < 0.002 and abs(psi(6, 'psi_EN')[0] - 0.532) < 0.002
ROWS_A = [('E2N', 'Enclave to native (E2N)'), ('E2M', 'Enclave to mixed (E2M)'), ('E2E', 'Enclave to enclave (E2E)'),
          ('M2N', 'Mixed to native (M2N)'), ('M2M', 'Mixed to mixed (M2M)'), ('M2E', 'Mixed to enclave (M2E)'),
          ('N2M', 'Native to mixed (N2M)'), ('N2E', 'Native to enclave (N2E)'),
          ('psi_EN', 'Enclave and native, $\\exp(\\psi_{\\mathrm{EN}})$'),
          ('psi_MN', 'Mixed and native, $\\exp(\\psi_{\\mathrm{MN}})$'),
          ('psi_EM', 'Enclave and mixed, $\\exp(\\psi_{\\mathrm{EM}})$')]
# network regression, controls added one group at a time, and model (7) (S1 Table D)
NET = [post(run, 'psi_EN') for run in ('m5', 'm7', 'm8', 'm6', 'm10')]
G = pd.read_csv(TABA)
GSPEC = ['a', 'b', 'c', 'd', 'e']
GRAV = {src: [tuple(G[(G.source == src) & (G.spec == s) & (G.term == 'psi_EN')][['estimate', 'lo', 'hi']].iloc[0])
              for s in GSPEC] for src in ('SafeGraph', 'Neighborhood Patterns Plus')}
STEPS = ['Unadjusted', 'With distance', 'With distance\nand commuting', 'Adjusted', 'Race-adjusted']
NETLAB, SGLAB, NPLAB = 'Network regression', 'Gravity model, SafeGraph', 'Gravity model,\nNeighborhood Patterns Plus'
SERIES = [(NETLAB, NET, dict(marker='D', ms=4.6, color=INK, mec='white', mew=0.6)),
          (SGLAB, GRAV['SafeGraph'], dict(marker='s', ms=4.6, color='#7a7a7a', mec='white', mew=0.6)),
          (NPLAB, GRAV['Neighborhood Patterns Plus'], dict(marker='^', ms=5.2, mfc='white', mec=INK, mew=1.0, color=INK))]
SBAND = {SGLAB: [sb_interval('sg_%s_psi_EN' % k) for k in GSPEC], NPLAB: [sb_interval('np_%s_psi_EN' % k) for k in GSPEC]}
# delete-one-cluster jackknife intervals of the adjusted and race-adjusted network regressions (S1 Appendix)
JK = pd.read_csv(JACK).set_index(['spec', 'parameter'])
JBAND = {3: tuple(JK.loc[('full', 'psi_EN'), ['lo', 'hi']]), 4: tuple(JK.loc[('full_race', 'psi_EN'), ['lo', 'hi']])}
JCOL = '#b4b4b4'

fig = plt.figure(figsize=(6.5, 6.3))
XL = (0.45, 26)
TICKS = [0.5, 1, 2, 3, 5, 10, 20]
# ---- A
axA = fig.add_axes([0.355, 0.43, 0.62, 0.48])
yA = np.array([11.2, 10.2, 9.2, 7.7, 6.7, 5.7, 4.2, 3.2, 1.3, 0.3, -0.7])
for i, (k, lab) in enumerate(ROWS_A):
    for m, dy, kw in ((5, 0.17, dict(mfc='white', mec='#6f6f6f', mew=1.2, color='#6f6f6f')),
                      (6, -0.17, dict(color=INK, mec='white', mew=0.6))):
        est, lo, hi = psi(m, k) if k.startswith('psi') else contrast(m, k)
        axA.plot(np.exp([lo, hi]), [yA[i] + dy] * 2, color=kw['color'], lw=1.3, solid_capstyle='butt', zorder=2)
        axA.plot(np.exp(est), yA[i] + dy, 'o', ms=5.2, zorder=3, **{k2: v for k2, v in kw.items() if k2 != 'color'},
                 color=kw['color'])
    rowlabel(axA, yA[i], lab)
for yb in (8.45, 4.95, 2.4):
    axA.axhline(yb, color=GRID, lw=0.8, zorder=0)
axA.axvline(1, color=AXIS, lw=1.0, zorder=1)
axA.set_xscale('log'); ratio_axis(axA.xaxis, TICKS); axA.set_xlim(*XL)
axA.set_ylim(-1.3, 12.5); axA.set_yticks([])
axA.grid(axis='x', color=GRID, lw=0.6); axA.set_axisbelow(True)
clean(axA)
axA.set_xlabel('Ratio of typical relational strengths, or odds ratio (logarithmic scale)')
for y, s_ in ((12.15, 'Contrasts with native-to-native pairs (N2N)'), (2.0, 'Odds ratios')):
    rowhead(axA, y, s_, x=-0.555)
letter(fig, 0.012, 0.965, 'A')
hA = [Line2D([], [], marker='o', ls='-', lw=1.3, ms=5.2, mfc='white', mec='#6f6f6f', mew=1.2, color='#6f6f6f',
             label='Unadjusted model'),
      Line2D([], [], marker='o', ls='-', lw=1.3, ms=5.2, color=INK, mec='white', mew=0.6,
             label='Adjusted model')]
fig.legend(handles=hA, loc='upper left', bbox_to_anchor=(0.35, 0.99), ncol=2, handletextpad=0.4, columnspacing=1.6)
# ---- B
axB = fig.add_axes([0.355, 0.075, 0.62, 0.25])
yB = np.arange(len(STEPS))[::-1].astype(float)
for j, (name, vals, kw) in enumerate(SERIES):
    for i, (est, lo, hi) in enumerate(vals):
        y = yB[i] + (1 - j) * 0.24
        if name in SBAND:
            blo, bhi = SBAND[name][i]
            axB.add_patch(Rectangle((np.exp(blo), y - 0.1), np.exp(bhi) - np.exp(blo), 0.2,
                                    facecolor=BAND, edgecolor='none', zorder=1))
        if name == NETLAB and i in JBAND:
            blo, bhi = JBAND[i]
            axB.add_patch(Rectangle((np.exp(blo), y - 0.1), np.exp(bhi) - np.exp(blo), 0.2,
                                    facecolor=JCOL, edgecolor='none', zorder=1))
        axB.plot(np.exp([lo, hi]), [y, y], color=kw.get('mec') if kw.get('mfc') == 'white' else kw['color'], lw=1.2,
                 solid_capstyle='butt', zorder=2)
        axB.plot(np.exp(est), y, ls='', zorder=3, **kw)
for i, s_ in enumerate(STEPS):
    rowlabel(axB, yB[i], s_, linespacing=1.0)
axB.axvline(1, color=AXIS, lw=1.0, zorder=0)
axB.set_xscale('log'); ratio_axis(axB.xaxis, TICKS); axB.set_xlim(*XL)
axB.set_ylim(-0.6, len(STEPS) - 0.4); axB.set_yticks([])
axB.grid(axis='x', color=GRID, lw=0.6); axB.set_axisbelow(True)
clean(axB)
axB.set_xlabel('Odds ratio of enclave and native tracts (logarithmic scale)')
letter(fig, 0.012, 0.355, 'B')
fig.text(0.045, 0.355, 'Enclave and native tracts, as controls are added', fontweight='bold', color=INK, va='baseline')
hB = [Line2D([], [], ls='', **kw, label=name) for name, _, kw in SERIES]
hB.append(Rectangle((0, 0), 1, 1, facecolor=JCOL, edgecolor='none', label='Jackknife interval'))
hB.append(Rectangle((0, 0), 1, 1, facecolor=BAND, edgecolor='none', label='Spatial-bootstrap interval'))
axB.legend(handles=hB, loc='lower right', ncol=1, handletextpad=0.3, borderaxespad=0.2, frameon=True,
           facecolor='white', edgecolor='white', framealpha=1.0)
plosfig.finish(fig, OUT, 'fig_ame_coefficients')
print('Fig 4 B: network', [round(v[0], 2) for v in NET], 'gravity', [round(v[0], 2) for v in GRAV['SafeGraph']],
      'second source', [round(v[0], 2) for v in GRAV['Neighborhood Patterns Plus']],
      'spatial', {k: [tuple(np.round(b, 2)) for b in v] for k, v in SBAND.items()})

# ======================================================================================================================
# Fig 5
# ======================================================================================================================
t = pd.read_csv(os.path.join(A_, 'exposure', 'tract_exposure_measures.csv'), dtype={'tract10': str})
b = pd.read_csv(os.path.join(A_, 'sensitivity', 'benchmarks_by_tract_rev8.csv'), dtype={'tract10': str})
d = t.merge(b, on='tract10', how='inner', validate='one_to_one')
assert len(d) == 397
f, nb = d.fb, d['pop'] - d.fb


def gap(v):
    return 100 * ((f * d[v]).sum() / f.sum() - (nb * d[v]).sum() / nb.sum())


ROWS = [('Residence', 'res', 'obs'), ('Activity space, all time', 'act', 'obs'),
        ('Activity space, away from home', 'away', 'obs'), ('Away from home, second source', 'np_away', 'obs'),
        ('Gravity with jobs (main)', 'gravity_out', 'fit'),
        ('Gravity without jobs', 'gravity_nojobs_out', 'fit'),
        ('Gravity, distance only', 'gravity_distance_out', 'fit'),
        ('Margin-preserving', None, 'fit'),
        ('Exponent 0.5', 'invdist_0.5_out', 'fix'), ('Exponent 1 (distance-based)', 'invdist_1.0_out', 'fix'),
        ('Exponent 1.5', 'invdist_1.5_out', 'fix'), ('Exponent 2', 'invdist_2.0_out', 'fix'),
        ('Exponent 3', 'invdist_3.0_out', 'fix')]
vals = pd.DataFrame([(lab, gap(c) if c else CF['counterfactual_types']['gap'], k) for lab, c, k in ROWS],
                    columns=['label', 'gap', 'kind'])
obs_gap = vals.gap[2]
assert abs(obs_gap - 1.86) < 0.005 and abs(vals.gap[4] - 1.41) < 0.005 and abs(vals.gap[7] - 1.38) < 0.005
EXC_IV = {4: sb_interval('excess_grav'), 5: sb_interval('excess_nojobs'), 6: sb_interval('excess_dist'),
          7: sb_interval('excess_mp')}
gap_iv = sb_interval('gap_obs')

fig = plt.figure(figsize=(6.5, 6.4))
ypos = np.array([12.6, 11.6, 10.6, 9.6, 8.0, 7.0, 6.0, 5.0, 3.4, 2.4, 1.4, 0.4, -0.6])
axA = fig.add_axes([0.365, 0.475, 0.37, 0.44])
axB = fig.add_axes([0.785, 0.475, 0.195, 0.44])
axA.axvspan(*gap_iv, color=BAND, zorder=0, lw=0)
axA.axvline(obs_gap, color=INK2, lw=0.8, ls=(0, (3, 2)), zorder=1)
for i, r in vals.iterrows():
    y = ypos[i]
    if r.kind == 'obs':
        axA.plot(r.gap, y, 'o', ms=5.6, color=INK, mec='white', mew=0.6, zorder=3)
    elif r.kind == 'fit':
        axA.plot(r.gap, y, 'o', ms=5.6, mfc='white', mec=INK, mew=1.3, zorder=3)
    else:
        axA.plot(r.gap, y, 'o', ms=5.0, mfc='white', mec='#8c8c8c', mew=1.1, zorder=3)
    axA.plot([0, r.gap], [y, y], color='#d8d8d8', lw=0.8, zorder=2)
    rowlabel(axA, y, r.label, dx=0.02, color=INK if r.kind == 'obs' else INK2)
    if r.kind == 'fit':
        exc = obs_gap - r.gap
        right = exc + 0.03
        if i in EXC_IV:
            axB.plot(EXC_IV[i], [y, y], color=INK, lw=1.3, solid_capstyle='butt', zorder=2)
            right = EXC_IV[i][1] + 0.02
        axB.plot(exc, y, 'D', ms=4.6, color=INK, mec='white', mew=0.6, zorder=3)
        axB.text(right + 0.02, y, '%.2f' % exc, ha='left', va='center', color=INK2, fontsize=8)
for ax, xmax in ((axA, 8), (axB, 1.0)):
    ax.set_xlim(0, xmax); ax.set_ylim(-1.2, 14.0); ax.set_yticks([])
    ax.grid(axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
    clean(ax)
axB.set_xticks([0, 0.5, 1.0]); axB.set_xticklabels(['0', '0.5', '1'])
axA.set_xlabel('County gap, foreign-born minus native-born\nresidents (percentage points)')
axB.set_xlabel('Excess of the observed gap\n(percentage points)')
for y, s_ in ((13.5, 'Observed'), (8.9, 'Fitted benchmarks, away from home'), (4.3, 'Inverse distance, fixed exponents')):
    rowhead(axA, y, s_, x=-0.955)
letter(fig, 0.012, 0.965, 'A')
fig.text(axB.get_position().x0 - 0.03, 0.925, 'B', fontsize=11, fontweight='bold', color=INK, va='baseline')
handles = [Line2D([], [], marker='o', ls='', ms=5.6, color=INK, mec='white', label='Observed'),
           Line2D([], [], marker='o', ls='', ms=5.6, mfc='white', mec=INK, mew=1.3, label='Fitted benchmark'),
           Line2D([], [], marker='o', ls='', ms=5.0, mfc='white', mec='#8c8c8c', mew=1.1, label='Fixed exponent'),
           Rectangle((0, 0), 1, 1, color=BAND, label='Observed away from home,\nspatial-bootstrap 95% interval')]
fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.22, 1.0), ncol=2, handletextpad=0.3,
           columnspacing=1.4)
# ---- C: distributions across tracts
letter(fig, 0.012, 0.355, 'C')
specs = [('res', 'Where residents live'), ('gravity_out', 'Gravity benchmark'), ('away', 'Away from home')]
grid = np.linspace(0, 0.65, 400)
BOUNDS = {g: (d.loc[d.group == g, 'res'].min(), d.loc[d.group == g, 'res'].max()) for g in TYPES}
CUT = {'native': (0.0, BOUNDS['native'][1]), 'mixed': (BOUNDS['native'][1], BOUNDS['mixed'][1]),
       'enclave': (BOUNDS['mixed'][1], 1.0)}


def kde_reflect(x, a, b, xs):
    """Kernel density on [a, b], reflected at both ends, so that it does not cross the cut-offs of the types."""
    k = gaussian_kde(x)
    y = k(xs) + k(2 * a - xs) + k(2 * b - xs)
    y[(xs < a) | (xs > b)] = 0.0
    return y


dens = {(c, g): (kde_reflect(d.loc[d.group == g, c], *CUT[g], grid) if c == 'res' else
                 gaussian_kde(d.loc[d.group == g, c])(grid)) for c, _ in specs for g in TYPES}
ymax = max(v.max() for v in dens.values()) * 1.05
for i, (c, title) in enumerate(specs):
    ax = fig.add_axes([0.06 + i * 0.315, 0.085, 0.285, 0.24])
    for g in TYPES:
        ax.plot(100 * grid, dens[c, g], color=COL[g], lw=1.5)
        med = d.loc[d.group == g, c].median()
        ax.plot(100 * med, 0, marker='^', ms=6, color=COL[g], mec=EDGE[g] if g == 'mixed' else COL[g], mew=0.6,
                clip_on=False, zorder=4)
    ax.set_xlim(0, 65); ax.set_ylim(0, ymax); ax.set_yticks([])
    ax.set_title(title, loc='left', fontsize=8.5, color=INK, pad=3)
    ax.set_xticks([0, 20, 40, 60]); ax.set_xticklabels(['0%', '20%', '40%', '60%'])
    ax.grid(axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
    clean(ax)
    if i == 0:
        ax.set_ylabel('Density of tracts')
        for g, x, y in (('native', 20, 0.80), ('mixed', 21, 0.56), ('enclave', 46, 0.47)):
            ax.text(x, y * ymax, NAME[g], color=INK, ha='center', va='bottom')
    if i == 1:
        ax.set_xlabel('Foreign-born share of the surroundings (triangles: medians)')
handles = [Line2D([], [], color=COL[g], lw=1.6, label=NAME[g] + ' tracts') for g in TYPES]
fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.20, 0.335), ncol=3, columnspacing=1.4)
plosfig.finish(fig, OUT, 'fig_exposure')
print(vals.round(2).to_string())
print('Fig 5: observed gap spatial interval', np.round(gap_iv, 2), 'excess intervals', {k: np.round(v, 2) for k, v in EXC_IV.items()})

# ======================================================================================================================
# Fig 7
# ======================================================================================================================
K = {'enclave': 'E', 'mixed': 'M', 'native': 'N'}
OBS_T = R8['observed']['trips']
BEN_T = {'with': R8['benchmarks']['gravity']['trips'], 'without': R8['benchmarks']['gravity_nojobs']['trips']}
fig = plt.figure(figsize=(6.5, 3.7))
axA = fig.add_axes([0.17, 0.17, 0.33, 0.62])
ylab = []
for i, g in enumerate(TYPES):
    for j, h in enumerate(TYPES):
        y = (2 - i) * 1.0 + (1 - j) * 0.27
        o = OBS_T[K[g]][K[h]]
        r_with, r_without = o / BEN_T['with'][K[g]][K[h]], o / BEN_T['without'][K[g]][K[h]]
        axA.plot([r_with, r_without], [y, y], color='#d0d0d0', lw=1.6, zorder=1, solid_capstyle='butt')
        axA.plot(r_without, y, 'o', ms=5.0, mfc='white', mec=COL[h], mew=1.3, zorder=3)
        axA.plot(r_with, y, 'o', ms=5.2, color=COL[h], mec=EDGE[h], mew=0.6, zorder=4)
axA.axvline(1, color=AXIS, lw=1.0, zorder=0)
axA.set_xscale('log'); ratio_axis(axA.xaxis, [0.8, 0.9, 1, 1.1, 1.25]); axA.set_xlim(0.74, 1.34)
axA.set_yticks([2, 1, 0]); axA.set_yticklabels(['Residents of\n%s tracts' % NAME[g].lower() for g in TYPES], color=INK)
axA.set_ylim(-0.55, 2.55)
axA.grid(axis='x', color=GRID, lw=0.6); axA.set_axisbelow(True)
clean(axA); axA.tick_params(axis='y', length=0)
axA.set_xlabel('Observed share of time away from home\nover the share under the benchmark (log scale)')
hA = [Line2D([], [], marker='o', ls='', ms=5.2, color=COL[h], mec=EDGE[h], mew=0.6, label='in %s tracts' % NAME[h].lower())
      for h in TYPES]
fig.legend(handles=hA, loc='upper left', bbox_to_anchor=(0.005, 1.0), ncol=3, handletextpad=0.1, columnspacing=0.8)
hA2 = [Line2D([], [], marker='o', ls='', ms=5.2, color='#555555', mec='white', label='gravity benchmark with jobs'),
       Line2D([], [], marker='o', ls='', ms=5.0, mfc='white', mec='#555555', mew=1.3, label='without jobs')]
fig.legend(handles=hA2, loc='upper left', bbox_to_anchor=(0.005, 0.93), ncol=2, handletextpad=0.1, columnspacing=0.8)
letter(fig, 0.012, 0.80, 'A')
# ---- B: departures of the trips out by benchmark
BEN_B = [('Gravity with jobs (main)', R8['benchmarks']['gravity'], ('dep_grav_E', 'dep_grav_N')),
         ('Gravity without jobs', R8['benchmarks']['gravity_nojobs'], ('dep_nojobs_E', 'dep_nojobs_N')),
         ('Gravity, distance only', R8['benchmarks']['gravity_distance'], ('dep_dist_E', 'dep_dist_N')),
         ('Margin-preserving', {'out_E': CF['counterfactual_types']['dep_out_E'] / 100,
                                'out_N': CF['counterfactual_types']['dep_out_N'] / 100}, ('dep_mp_E', 'dep_mp_N')),
         ('Distance-based\n(exponent 1)', R8['benchmarks']['invdist_1.0'], None)]
axB = fig.add_axes([0.73, 0.17, 0.25, 0.62])
for i, (lab, bm, keys) in enumerate(BEN_B):
    y = len(BEN_B) - 1 - i
    for j, g in enumerate(('enclave', 'native')):
        yy = y + (0.14 if g == 'enclave' else -0.14)
        v = 100 * bm['out_' + K[g]]
        if keys:
            lo, hi = sb_interval(keys[j])
            axB.plot([lo, hi], [yy, yy], color=COL[g], lw=1.3, solid_capstyle='butt', zorder=2)
        axB.plot(v, yy, 'o', ms=5.2, color=COL[g], mec='white', mew=0.6, zorder=3)
    rowlabel(axB, y, lab, dx=0.03, linespacing=1.0)
axB.axvline(0, color=AXIS, lw=1.0, zorder=0)
axB.set_xlim(-3, 3); axB.set_xticks([-3, -2, -1, 0, 1, 2, 3])
axB.set_xticklabels(['−3', '−2', '−1', '0', '+1', '+2', '+3'])
axB.set_ylim(-0.6, len(BEN_B) - 0.4); axB.set_yticks([])
axB.grid(axis='x', color=GRID, lw=0.6); axB.set_axisbelow(True)
clean(axB)
axB.set_xlabel('Trips out minus the benchmark\n(percentage points)')
hB = [Line2D([], [], marker='o', ls='-', lw=1.3, ms=5.2, color=COL[g], mec='white',
             label='Trips out of %s tracts' % NAME[g].lower()) for g in ('enclave', 'native')]
fig.legend(handles=hB, loc='upper left', bbox_to_anchor=(0.62, 1.0), ncol=1, handletextpad=0.3, columnspacing=1.2)
fig.text(0.57, 0.80, 'B', fontsize=11, fontweight='bold', color=INK, va='baseline')
plosfig.finish(fig, OUT, 'fig_trips_and_visitors')
for g in TYPES:
    print('Fig 7 A', g, {h: (round(OBS_T[K[g]][K[h]] / BEN_T['with'][K[g]][K[h]], 3),
                             round(OBS_T[K[g]][K[h]] / BEN_T['without'][K[g]][K[h]], 3)) for h in TYPES})
print('Fig 7 B', [(lab.replace('\n', ' '), round(100 * bm['out_E'], 2), round(100 * bm['out_N'], 2)) for lab, bm, _ in BEN_B])
