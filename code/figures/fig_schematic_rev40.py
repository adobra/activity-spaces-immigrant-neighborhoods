"""fig_schematic_rev40.py - Fig 1: schematic of the approach (main text, Methods), after Fig A1 of Zhang and Cheng (2025).

A: relational strengths, the shares of a tract's residents' time spent in each tract, home tract included.
B: the three sources of contact that make up exposure: fellow residents in the home tract, the residents of the tracts
   visited (trips out), and visitors from other tracts (visitors in).
C: the comparison with geography: the time away from home that residents spend in each tract, observed and as the
   gravity benchmark of distance, population and jobs predicts.
Run: python3 fig_schematic_rev40.py OUT_DIR
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

OUT = sys.argv[1]
plosfig.style()
plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': plosfig.FAMILY,
                     'mathtext.it': plosfig.FAMILY + ':italic', 'mathtext.bf': plosfig.FAMILY + ':bold'})
INK, INK2, FILL, EDGE = plosfig.INK, plosfig.INK2, plosfig.FILL, plosfig.EDGE
R = 0.075                     # radius of a tract, in axis units
PW = 2.0                      # panel width and height (in)
W, H = 6.5, 3.6


def node(ax, x, y, typ, lab):
    ax.add_patch(Circle((x, y), R, facecolor=FILL[typ], edgecolor='white' if typ != 'mixed' else EDGE[typ], lw=1.0,
                        zorder=5))
    ax.text(x, y, lab, ha='center', va='center', color='white' if typ != 'mixed' else INK, fontsize=9,
            fontweight='bold', zorder=6,
            fontstyle='italic')


def arrow(ax, p, q, lw, color=INK, ls='-', rad=0.0, off=0.0):
    p, q = np.array(p, float), np.array(q, float)
    if off:                                       # shift sideways, to draw two arrows between the same tracts
        v = q - p
        nrm = np.array([-v[1], v[0]]) / np.linalg.norm(v)
        p, q = p + off * nrm, q + off * nrm
    shrink = R * PW * 72 + 1.5
    a = FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=7 + 1.6 * lw, lw=lw, color=color, ls=ls,
                        shrinkA=shrink, shrinkB=shrink, connectionstyle='arc3,rad=%g' % rad, zorder=3,
                        capstyle='butt', joinstyle='miter')
    ax.add_patch(a)


def panel(fig, x0, letter, title):
    ax = fig.add_axes([x0, 0.31, PW / W, PW / H])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect('equal')
    ax.set_axis_off()
    fig.text(x0, 0.965, letter, fontsize=11, fontweight='bold', color=INK, va='top')
    fig.text(x0 + 0.03, 0.958, title, fontsize=9, color=INK, va='top')
    return ax


fig = plt.figure(figsize=(W, H))

# ---- A: relational strengths ----------------------------------------------------------------------------------------
ax = panel(fig, 0.01, 'A', 'Where residents spend their time')
j = (0.30, 0.50)
node(ax, *j, 'enclave', 'j')
dests = [((0.70, 0.86), 'enclave', 3.6), ((0.88, 0.56), 'enclave', 2.6), ((0.80, 0.22), 'mixed', 1.6),
         ((0.45, 0.10), 'native', 0.7)]
for (x, y), typ, w in dests:
    node(ax, x, y, typ, 'k')
    arrow(ax, j, (x, y), w)
loop = FancyArrowPatch((j[0] - 0.05, j[1] + 0.06), (j[0] - 0.05, j[1] - 0.06), arrowstyle='-|>', mutation_scale=12,
                       lw=3.0, color=INK, connectionstyle='arc3,rad=1.9', shrinkA=0, shrinkB=0, zorder=3)
ax.add_patch(loop)
ax.text(0.47, 0.73, r'$\theta_{j,k}$', ha='center', va='center', color=INK, fontsize=10)
ax.text(0.05, 0.36, r'$\theta_{j,j}$', ha='left', va='top', color=INK, fontsize=10)   # rev 40: as theta_jk
fig.text(0.01, 0.275, 'Relational strength: share of the\nassigned time of the residents of\n'
         'tract j spent in tract k (widths).', va='top', color=INK2)

# ---- B: sources of contact --------------------------------------------------------------------------------------------
ax = panel(fig, 0.345, 'B', 'Sources of contact')
j = (0.50, 0.50)
node(ax, *j, 'enclave', 'j')
for (x, y), typ in (((0.88, 0.82), 'mixed'), ((0.88, 0.18), 'native')):
    node(ax, x, y, typ, 'k')
    arrow(ax, j, (x, y), 2.0)
for (x, y), typ in (((0.12, 0.82), 'native'), ((0.12, 0.18), 'enclave')):
    node(ax, x, y, typ, 'l')
    arrow(ax, (x, y), j, 2.0, color='#8a8a8a')
loop = FancyArrowPatch((j[0] - 0.06, j[1] - 0.05), (j[0] + 0.06, j[1] - 0.05), arrowstyle='-|>', mutation_scale=10,
                       lw=2.0, color=INK, connectionstyle='arc3,rad=1.9', shrinkA=0, shrinkB=0, zorder=3)
ax.add_patch(loop)
ax.text(0.50, 0.25, 'Fellow\nresidents', ha='center', va='top', color=INK)
ax.text(0.84, 0.50, 'Trips out:\nresidents of\nthe tracts\nvisited', ha='center', va='center', color=INK)
ax.text(0.16, 0.50, 'Visitors in:\ntheir home\ntracts', ha='center', va='center', color=INK2)
fig.text(0.345, 0.275, 'Exposure of tract j: foreign-born\nshare of the people its residents\n'
         'meet, weighted by time.', va='top', color=INK2)

# ---- C: comparison with geography -------------------------------------------------------------------------------------
ax = panel(fig, 0.68, 'C', 'Compared with the benchmark')
j = (0.13, 0.50)
node(ax, *j, 'native', 'j')
dests = [((0.52, 0.84), 'native', 2.8, 2.1), ((0.72, 0.50), 'mixed', 2.2, 2.3), ((0.56, 0.14), 'enclave', 0.9, 1.5)]
for (x, y), typ, w_obs, w_ben in dests:
    node(ax, x, y, typ, 'k')
    arrow(ax, j, (x, y), w_obs, off=0.028)
    arrow(ax, j, (x, y), w_ben, color='#9a9a9a', ls=(0, (2.0, 1.2)), off=-0.028)
ax.plot([0.00, 0.10], [0.11, 0.11], color=INK, lw=2.0)
ax.text(0.12, 0.11, 'Observed', va='center', ha='left', color=INK)
ax.plot([0.00, 0.10], [0.02, 0.02], color='#9a9a9a', lw=2.0, ls=(0, (2.0, 1.2)))
ax.text(0.12, 0.02, 'Benchmark', va='center', ha='left', color=INK2)
fig.text(0.68, 0.275, 'Benchmark: time away from home\nallocated by distance, population,\n'
         'and jobs. Departure: observed\nminus benchmark.', va='top', color=INK2)

handles = [plt.Line2D([], [], marker='o', ls='', ms=8, color=FILL[g], markeredgecolor=EDGE[g] if g == 'mixed' else FILL[g],
                      label=plosfig.NAME[g] + ' tract')
           for g in plosfig.TYPES]
fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, -0.005), ncol=3, columnspacing=2.0,
           handletextpad=0.2)
plosfig.finish(fig, OUT, 'fig_schematic')
