"""fig_conational_rev11.py - co-national isolation for the 15 most common countries of birth (S2 Appendix, Fig E).

For each country: the share of people born there in the tracts where they live, in the activity spaces of those tracts
(home tract included), away from home, and away from home under the gravity benchmark, each relative to the country's
share of the county population (the uncorrected values of S2 Appendix, Table U).
Run: python3 fig_conational_rev11.py SOURCE OUT_DIR
  SOURCE  results/sensitivity/robustness_tract.json (its entry conational, from robustness_tract.py), or the LaTeX
          source of the S2 Appendix (its table of co-national isolation)
"""
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter

S2, OUT = sys.argv[1:3]
plosfig.style()
INK, INK2, GRID = plosfig.INK, plosfig.INK2, plosfig.GRID
rows = []
if S2.endswith('.json'):
    import json
    SHORT = {'China (excl. Hong Kong and Taiwan)': 'China', 'United Kingdom (inc. Crown Dependencies)': 'United Kingdom'}
    for k, v in json.load(open(S2))['conational'].items():
        rows.append([SHORT.get(k, k), v['residents'], v['residence'], v['activity'], v['away'], v['eq12'],
                     v['gravity']])
else:
    tex = open(S2).read()
    block = tex[re.search(r'\\textbf\{Table [A-Z]\.\} Co-national isolation', tex).start():]
    block = block[block.index(r'\midrule'):block.index(r'\bottomrule')]
    for line in block.split(r'\\'):
        cells = [c.strip() for c in line.replace(r'\midrule', '').split('&')]
        if len(cells) == 9 and cells[0]:      # the table with the values corrected for the sampling error of the ACS
            cells = cells[:3] + [cells[4]] + cells[6:]
        if len(cells) == 7 and cells[0]:
            rows.append([cells[0], int(cells[1].replace(',', ''))] + [float(c) for c in cells[2:]])
D = pd.DataFrame(rows, columns=['country', 'residents', 'res', 'act', 'away', 'invdist', 'grav'])
assert len(D) == 15, D
D = D.sort_values('res')

fig = plt.figure(figsize=(6.5, 4.3))
ax = fig.add_axes([0.20, 0.12, 0.77, 0.74])
y = np.arange(len(D))
for i, r in enumerate(D.itertuples()):
    ax.plot([r.away, r.res], [i, i], color='#d4d4d4', lw=2, zorder=1, solid_capstyle='butt')
    ax.plot(r.grav, i, marker='|', ms=11, mew=1.6, color=INK, zorder=2)
    ax.plot(r.res, i, 'o', ms=5.6, color=INK, mec='white', mew=0.6, zorder=4)
    ax.plot(r.act, i, 'o', ms=5.6, mfc='white', mec=INK, mew=1.3, zorder=4)
    ax.plot(r.away, i, 'D', ms=5.0, color='#7a7a7a', mec='white', mew=0.5, zorder=5)
ax.set_yticks(y)
ax.set_yticklabels(D.country, color=INK)
ax.set_xscale('log')
ax.xaxis.set_major_locator(FixedLocator([1, 1.5, 2, 3, 5, 7, 10, 15]))
ax.xaxis.set_minor_locator(NullLocator())
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: '%g×' % v))
ax.set_xlim(0.95, 17)
ax.set_ylim(-0.7, len(D) - 0.3)
ax.set_xlabel('Share of people born in the same country, relative to that country’s share of the county population')
ax.grid(axis='x', color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.tick_params(axis='y', length=0)
for sp in ('top', 'right', 'left'):
    ax.spines[sp].set_visible(False)
handles = [Line2D([], [], marker='o', ls='', ms=5.6, color=INK, mec='white', label='Where they live'),
           Line2D([], [], marker='o', ls='', ms=5.6, mfc='white', mec=INK, mew=1.3,
                  label='Activity space of their tracts, home tract included'),
           Line2D([], [], marker='D', ls='', ms=5.0, color='#7a7a7a', mec='white',
                  label='Away from home'),
           Line2D([], [], marker='|', ls='', ms=11, mew=1.6, color=INK,
                  label='Away from home, gravity benchmark')]
fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.0, 1.0), ncol=2, handletextpad=0.3,
           columnspacing=1.4)
plosfig.finish(fig, OUT, 'fig_conational')
D['away_minus_grav'] = (D.away - D.grav).round(2)
print(D.to_string(index=False))
