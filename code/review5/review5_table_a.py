"""np_table_a.py - gravity models of the flows of the second source (S2 Table A, Neighborhood Patterns Plus) with the
shares of stopping devices over all destinations of each home tract, home tract included, the same normalization as
the relational strengths of SafeGraph, the second-source benchmarks (S2 Table S), and the spatial block bootstrap of
S2 Table Q. Dyad-robust 95% confidence intervals. Tract-pair aggregates only.
Run: python3 np_table_a.py OUT_CSV"""
import sys

import numpy as np
import pandas as pd
import os
PROJECT = os.environ.get('R5_PROJECT', os.environ.get('PROJECT_DIR', os.getcwd()))
INP = os.environ.get('R5_INPUTS', os.path.join(PROJECT, 'Analysis', 'sensitivity', 'review5', 'inputs'))
SG = os.environ.get('SG_DATA', os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data')))

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # code/
from ppml_gravity import ppml_fe, dyad_robust  # noqa: E402

OUT = sys.argv[1]
trk = pd.read_csv(INP + '/tracts_review5.csv', dtype={'tract10': str})
ids = list(trk.tract10)
n = len(ids)
pos = {g: i for i, g in enumerate(ids)}
typ = trk.type.values
od = pd.read_csv(SG + '/dewey/derived/np_kc_od_tract2010_2019_total.csv', dtype={'home_tract10': str, 'dest_tract10': str})
od = od[od.home_tract10.isin(pos) & od.dest_tract10.isin(pos)]
V = np.zeros((n, n))
V[od.home_tract10.map(pos).values, od.dest_tract10.map(pos).values] = od.visitors.values
VN = V / V.sum(1, keepdims=True)
T = pd.read_csv(SG + '/derived/ame/theta_397.csv', dtype={'home_tract10': str}).set_index('home_tract10')
T.columns = T.columns.astype(str)
Th = T.loc[ids, ids].values
Th = Th / Th.sum(1, keepdims=True)

dy = pd.read_csv(INP + '/dyads_review5.csv.gz', dtype={'home_tract10': str, 'dest_tract10': str})
o = dy.home_tract10.map(pos).values
d = dy.dest_tract10.map(pos).values
z = lambda v: (v - v.mean()) / v.std(ddof=1)
ld = np.log(dy.dist_km.values)
knots = np.quantile(ld, np.linspace(0, 1, 5))
lo, hi = knots[0], knots[-1]
dd = lambda x, j: (np.maximum(x - knots[j], 0) ** 3 - np.maximum(x - hi, 0) ** 3) / (hi - knots[j])
Bm = np.column_stack([ld - lo] + [dd(ld, j) - dd(ld, 3) for j in range(3)])
Bm = (Bm - Bm.mean(0)) / Bm.std(0)
inter = np.column_stack([((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')])
cov = {'comm': z(np.log1p(dy.commuters.values)), 'dinc': z(dy.dinc.values), 'ddens': z(dy.ddens.values),
       'drace': z(dy.race_diss.values), 'dpi': z(dy.dpi.values)}
SPECS = [('a', True, []), ('b', True, ['spl']), ('c', True, ['spl', 'comm']), ('d', True, ['spl', 'comm', 'dinc', 'ddens']),
         ('e', True, ['spl', 'comm', 'dinc', 'ddens', 'drace']), ('f', False, ['spl', 'comm', 'dinc', 'ddens', 'dpi']),
         ('g', False, ['spl', 'comm', 'dinc', 'ddens', 'drace', 'dpi'])]
L = {'psi_EN': np.array([1, 0, 0, 0.]), 'psi_MN': np.array([0, 0, 0, 1.]), 'psi_EM': np.array([1, -1, -1, 1.])}
rows = []
for src, Y in (('SafeGraph', Th), ('Neighborhood Patterns Plus', VN)):
    y = Y[o, d]
    for name, pt, cs in SPECS:
        cols, names = [], []
        if pt:
            cols.append(inter)
            names += ['E2E', 'E2M', 'M2E', 'M2M']
        for c in cs:
            if c == 'spl':
                cols.append(Bm)
                names += ['ns%d' % j for j in range(4)]
            else:
                cols.append(cov[c][:, None])
                names.append(c)
        X = np.column_stack(cols)
        beta, mu, Xt, it = ppml_fe(y, X, [(o, n), (d, n)])
        Vb = dyad_robust(Xt, y, mu, o, d, n)
        if pt:
            for k, w in L.items():
                wv = np.zeros(len(beta))
                wv[:4] = w
                est, se = float(wv @ beta), float(np.sqrt(wv @ Vb @ wv))
                rows.append((src, name, k, est, se, est - 1.959964 * se, est + 1.959964 * se))
        for j, nm in enumerate(names):
            if nm in cov:
                se = float(np.sqrt(Vb[j, j]))
                rows.append((src, name, nm, float(beta[j]), se, beta[j] - 1.959964 * se, beta[j] + 1.959964 * se))
        print(src, name, 'done', flush=True)
pd.DataFrame(rows, columns=['source', 'spec', 'term', 'estimate', 'se', 'lo', 'hi']).to_csv(OUT, index=False)
