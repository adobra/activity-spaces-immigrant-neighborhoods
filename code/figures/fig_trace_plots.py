#!/usr/bin/env python3
"""fig_trace_plots.py - S1 Appendix, Figs A1 to A7: trace plots of the seven network regressions of the paper (the
distance, commuting, transit, controls-only, unadjusted, adjusted, and race-adjusted models), refitted with the latent
variables of the tracts paired with themselves drawn at every iteration (AME_DIAG=1). Each panel shows the saved draws
after the first 100 of the chain (one draw every 10 iterations) and their mean.

Run:  python3 code/figures/fig_trace_plots.py PROJECT_DIR OUT_DIR
  PROJECT_DIR  the project folder; reads Analysis/diag/draws_rev39.csv.gz (diag_draws_rev39.py, or results/diag/)
  OUT_DIR      where s1_trace_model1.pdf to s1_trace_model7.pdf go
Needs numpy, pandas, and matplotlib.
"""
import math
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig  # noqa: E402  (sets the Agg backend)
import matplotlib.pyplot as plt  # noqa: E402

PROJ, OUT = sys.argv[1:3]
os.makedirs(OUT, exist_ok=True)
D = pd.read_csv(os.path.join(PROJ, 'Analysis', 'diag', 'draws_rev39.csv.gz'))
W = {r: g.pivot(index='draw', columns='parameter', values='value') for r, g in D.groupby('run')}

TYPES = ['E2N', 'E2M', 'E2E', 'M2N', 'M2M', 'M2E', 'N2M', 'N2E']
LAB = {'land': 'Land area', 'dens': 'Population density', 'dist': 'Distance', 'comm': 'Commuters',
       'mhi': 'Median household income', 'transit': 'Transit service', 'race': 'Racial and ethnic dissimilarity'}
LAB.update({'delta_' + t: 'Contrast ' + t for t in TYPES})
SHORT = {'va': 'Sender variance', 'cab': 'Sender-receiver covariance', 'vb': 'Receiver variance',
         'rho': 'Dyadic correlation', 've': 'Residual variance', 'race': 'Racial and ethnic dissimilarity'}
ORDER = ['land', 'dens', 'dist', 'comm', 'mhi', 'transit', 'race'] + ['delta_' + t for t in TYPES] + \
        ['va', 'cab', 'vb', 'rho', 've']
MODELS = [('m1', 'Distance model'), ('m2', 'Commuting model'), ('m3', 'Transit model'), ('m4', 'Controls-only model'),
          ('m5', 'Unadjusted model'), ('m6', 'Adjusted model'), ('m10', 'Race-adjusted model')]

INK, INK2, AXIS, BLUE = '#191919', '#666666', '#c2c2c2', '#257de0'
plt.rcParams.update({'font.family': plosfig.FAMILY, 'font.size': 7.5, 'pdf.fonttype': 42, 'axes.edgecolor': AXIS,
                     'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.titlesize': 8,
                     'axes.titlecolor': INK, 'axes.titlelocation': 'left'})
for i, (run, name) in enumerate(MODELS, start=1):
    d = W[run]
    keys = [q for q in ORDER if q in d.columns]
    nc = 4
    nr = math.ceil(len(keys) / nc)
    fig, axes = plt.subplots(nr, nc, figsize=(7.0, 1.25 * nr + 0.3), squeeze=False)
    for ax, q in zip(axes.ravel(), keys):
        x = d[q].sort_index()
        ax.plot(x.index.values, x.values, color='#555555', lw=0.35)
        ax.axhline(x.mean(), color=BLUE, lw=0.9)
        ax.set_title(SHORT.get(q, LAB.get(q, q)), pad=2)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
        ax.tick_params(length=2, width=0.5, pad=1.5)
    for ax in axes.ravel()[len(keys):]:
        ax.axis('off')
    fig.tight_layout(h_pad=0.6, w_pad=0.8)
    fig.savefig(os.path.join(OUT, 's1_trace_model%d.pdf' % i))
    plt.close(fig)
    print('saved s1_trace_model%d.pdf (%s)' % (i, name))
