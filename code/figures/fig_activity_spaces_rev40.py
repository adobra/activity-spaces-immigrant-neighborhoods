"""fig_activity_spaces_rev40.py - S2 Appendix, Figs A and G: figures for the time-based activity spaces (PLOS ONE sizes, 7.5 in wide).

Run:  python3 fig_activity_spaces_rev40.py ANALYSIS_DIR OUT_DIR
  ANALYSIS_DIR  the project's Analysis folder (reads activity_spaces/*.csv, aggregates only)
  OUT_DIR       where the PDF and PNG files go

fig_ping_intervals      A: lengths of the intervals between consecutive pings of the same device; B: share of the
                        intervals whose two pings are in the same tract; C: share of the time in same-tract intervals
                        (no gap rule) that comes from intervals up to a given length. The gap threshold is marked.
fig_activity_spaces     A: number of 250 m cells in the level-gamma activity space (mean, median and quartiles);
                        B: rate ratios of the size model, residents of enclave and mixed tracts against residents of
                        native tracts; C: change in exposure to the foreign-born as the activity space grows from the
                        core activity space (gamma = 50), means with 95% confidence bands, by type of home tract.
                        Panels B and C use standard errors clustered by home tract when the files of
                        activity_space_tract_clustered.py are present.
"""
import sys, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter

A, OUT = sys.argv[1:3]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
COL, EDGE = plosfig.COL, plosfig.EDGE   # revision 32: the ordered palette of plosfig
NAME = {'enclave': 'Enclave', 'mixed': 'Mixed', 'native': 'Native'}
NEUTRAL = '#4d4d4d'
plosfig.style()
plt.rcParams.update({'font.size': 8, 'font.size': 8, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.titlecolor': INK, 'axes.titlesize': 8.5,
                     'axes.titlelocation': 'left', 'legend.frameon': False})
TAU = 60.0


def save(fig, name):
    plosfig.finish(fig, OUT, name)


def panel_letter(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=11, fontweight='bold', color=INK, ha='right', va='bottom')


def tidy(ax, grid='both'):
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def time_axis(ax, lo, hi, ticks=((1 / 6, '10 s'), (60, '1 h'), (14400, '10 d'))):
    ax.set_xscale('log'); ax.set_xlim(lo, hi)
    t = [(v, s) for v, s in ticks if lo <= v <= hi]
    ax.xaxis.set_major_locator(FixedLocator([v for v, _ in t])); ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([s for _, s in t], fontsize=7)


def tau_line(ax, label=True, y=0.97):
    ax.axvline(TAU, color=INK2, lw=0.9, ls='--', zorder=2)
    if label:
        ax.text(TAU * 1.12, y, 'gap threshold\n(60 min)', transform=ax.get_xaxis_transform(), color=INK2,
                fontsize=7, va='top', ha='left')


# ---- Fig: intervals between consecutive pings ------------------------------------------------------------------------
h = pd.read_csv(os.path.join(A, 'activity_spaces', 'interval_histogram.csv'))
h['n'] = h.same_tract + h.other
lo_min, hi_min = 10 ** h.log10_lo / 60, 10 ** h.log10_hi / 60
mid_min = 10 ** ((h.log10_lo + h.log10_hi) / 2) / 60
tot = h.n.sum()
fig = plt.figure(figsize=(6.5, 2.75))
W, B0, H0, GAP = 0.24, 0.20, 0.66, 0.10
ax = fig.add_axes([0.065, B0, W, H0])
m = lo_min >= 1 / 6                                     # from 10 s (shorter intervals are listed in the caption)
dens = 100 * h.n / tot                                  # percent of all intervals per bin of 0.05 on the log10 scale
xs = np.r_[lo_min[m].values, hi_min[m].values[-1]]
ax.stairs(dens[m].values, xs, fill=True, color='#9a9a9a', lw=0)   # rev 40: one filled histogram, so that the
ax.stairs(dens[m].values, xs, fill=False, color=NEUTRAL, lw=0.6)  # narrow bins do not look like a second series
time_axis(ax, 1 / 6, 10 * 1440)
ax.set_ylim(0, dens[m].max() * 1.18)
ax.set_ylabel('Share of intervals (%)')
ax.set_xlabel('Length of the interval (logarithmic scale)')
tidy(ax, 'y'); tau_line(ax)
for v, lab in ((47 / 60, '45 s'), (131 / 60, '2'), (5, '5'), (10, '10'), (20, '20 min')):
    i = int(np.argmin(np.abs(mid_min.values - v)))
    ax.text(mid_min[i], dens[i] + dens[m].max() * 0.02, lab, ha='center', va='bottom', fontsize=6.5, color=INK)
panel_letter(ax, 'A', x=-0.10, y=1.04)

ax = fig.add_axes([0.065 + W + GAP, B0, W, H0])
share = 100 * h.same_tract / h.n
mm = (lo_min >= 1 / 6) & (hi_min <= 10 * 1440) & (h.n >= 2000)
ax.plot(mid_min[mm], share[mm], color=NEUTRAL, lw=1.4, solid_capstyle='round')
time_axis(ax, 1 / 6, 10 * 1440)
ax.set_ylim(0, 100); ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel('Both pings in the same tract (%)')
ax.set_xlabel('Length of the interval (logarithmic scale)')
tidy(ax, 'y'); tau_line(ax, y=0.25)
panel_letter(ax, 'B', x=-0.10, y=1.04)

ax = fig.add_axes([0.065 + 2 * (W + GAP), B0, W, H0])
tsec = h.same_tract * 10 ** ((h.log10_lo + h.log10_hi) / 2)
cum = 100 * np.cumsum(tsec) / tsec.sum()
ax.plot(np.r_[1 / 60, hi_min.values], np.r_[0, cum.values], color=NEUTRAL, lw=1.4, solid_capstyle='round')
g = pd.read_csv(os.path.join(A, 'activity_spaces', 'time_by_gap_threshold.csv'))
g = g[g.tau_minutes > 0]
ax.plot(g.tau_minutes, 100 * g.share_of_no_gap_time, 'o', ms=3.2, color=INK, mec='white', mew=0.5, zorder=4)
time_axis(ax, 1, 80 * 1440, ticks=((1, '1 min'), (60, '1 h'), (14400, '10 d')))
ax.set_ylim(0, 100); ax.set_yticks([0, 25, 50, 75, 100])
ax.set_ylabel('Share of the time in one tract (%)')
ax.set_xlabel('Longest interval counted\n(logarithmic scale)')
tidy(ax, 'y'); tau_line(ax, label=False)
s60 = 100 * float(g.loc[g.tau_minutes == 60, 'share_of_no_gap_time'].iloc[0])
ax.annotate('%.0f%% at 60 min' % s60, (60, s60), xytext=(-60, 36), textcoords='offset points', fontsize=7, color=INK,
            arrowprops=dict(arrowstyle='-', color=INK2, lw=0.6, shrinkA=1, shrinkB=2))
panel_letter(ax, 'C', x=-0.10, y=1.04)
save(fig, 'fig_ping_intervals')

# ---- Fig: activity spaces of individual residents ----------------------------------------------------------------------
c = pd.read_csv(os.path.join(A, 'activity_spaces', 'activity_space_curves_cpt60.csv'))
# standard errors clustered by home tract (activity_space_tract_clustered.py) when available, else by device
def pick(name):
    f = os.path.join(A, 'activity_spaces', name % '_tract')
    return pd.read_csv(f if os.path.exists(f) else os.path.join(A, 'activity_spaces', name % ''))
rr = pick('activity_space_size_rr%s_cpt60.csv')
ch = pick('exposure_change_by_level%s_cpt60.csv')
fig = plt.figure(figsize=(6.5, 2.75))
ax = fig.add_axes([0.065, B0, W, H0])
sa = pd.read_csv(os.path.join(A, 'activity_spaces', 'activity_space_size_all_cpt60.csv'))   # all devices
gam = sa.gamma.values
ax.fill_between(gam, sa.q1, sa.q3, step='post', color='#e3e3e3', lw=0, label='Quartiles')
ax.step(gam, sa['median'], where='post', color=INK2, lw=1.0, label='Median')
ax.plot(gam, sa['mean'], color=INK, lw=1.5, label='Mean', solid_capstyle='round')
ax.set_yscale('log'); ax.set_xlim(50, 100); ax.set_ylim(0.85, 60)
ax.yaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 50])); ax.yaxis.set_minor_locator(NullLocator())
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: '%g' % v))
ax.set_xticks([50, 60, 70, 80, 90, 100])
ax.set_xlabel('Level of the activity space (%)')
ax.set_ylabel('Cells of 250 m (logarithmic scale)')
ax.legend(loc='upper left', fontsize=7, handlelength=1.4)
tidy(ax)
panel_letter(ax, 'A', x=-0.10, y=1.04)

ax = fig.add_axes([0.065 + W + GAP, B0, W, H0])
ax.axhline(1, color=INK2, lw=0.9, zorder=1)
for t, dx in (('enclave', -0.7), ('mixed', 0.7)):
    d = rr[rr.type == t]
    ax.vlines(d.gamma + dx, d.lo, d.hi, color=COL[t], lw=1.6, zorder=2)
    ax.plot(d.gamma + dx, d.rr, 'o', ms=4.2, color=COL[t], mec=EDGE[t], mew=0.6, zorder=3,
            label='%s vs native' % NAME[t])
ax.set_xlim(47, 98); ax.set_xticks([50, 60, 70, 80, 90])
ax.set_ylim(0.94, 1.19); ax.set_yticks([0.95, 1.0, 1.05, 1.10, 1.15])
ax.set_xlabel('Level of the activity space (%)')
ax.set_ylabel('Ratio of activity space sizes')
ax.legend(loc='upper left', fontsize=7, handletextpad=0.2)
tidy(ax, 'y')
panel_letter(ax, 'B', x=-0.10, y=1.04)

ax = fig.add_axes([0.065 + 2 * (W + GAP), B0, W, H0])
ax.axhline(0, color=INK2, lw=0.9, zorder=1)
for t in ('enclave', 'mixed', 'native'):
    d = ch[ch.type == t]
    ax.fill_between(d.gamma, d.diff_mean - 1.96 * d.diff_se, d.diff_mean + 1.96 * d.diff_se, color=COL[t], alpha=0.18,
                    lw=0)
    ax.plot(d.gamma, d.diff_mean, color=COL[t], lw=1.6, solid_capstyle='round', label=NAME[t])
ax.set_xlim(50, 100); ax.set_xticks([50, 60, 70, 80, 90, 100])
ax.set_ylim(-0.6, 1.0); ax.set_yticks([-0.5, 0, 0.5, 1.0])
ax.set_xlabel('Level of the activity space (%)')
ax.set_ylabel('Change from the core activity\nspace (percentage points)')
end = ch[ch.gamma == 100].set_index('type').diff_mean
for t in ('enclave', 'mixed', 'native'):
    ax.text(99, end[t] + (0.07 if t != 'enclave' else -0.07), NAME[t], ha='right',
            va='bottom' if t != 'enclave' else 'top', fontsize=7, color=INK)
tidy(ax, 'y')
panel_letter(ax, 'C', x=-0.10, y=1.04)
save(fig, 'fig_activity_spaces')
