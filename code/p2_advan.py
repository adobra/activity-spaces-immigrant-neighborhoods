"""p2_advan.py - departures from geography in the second mobility source.

For both sources, the gravity benchmark of the main text (PPML of the away-from-home shares with origin fixed effects,
the distance spline, and the log population and log(1 + jobs) of the destination) is fitted to that source's own
flows, together with the margin-preserving counterfactual of p2_counterfactual.py. Reported: county gap away from
home, its excess over each benchmark, and the departures of trips out by type.
Advan Neighborhood Patterns Plus: devices that stopped in each destination tract, by home tract, 2019 (total).
"""
import json

import numpy as np
import pandas as pd

from p2_common import SG, OUT, load, county_gap, ipf, ppml_fe, ns_basis

S = load()
n, o, d, typ, pi, pop, fb, ids = S['n'], S['o'], S['d'], S['typ'], S['pi'], S['pop'], S['fb'], S['ids']
nod = S['nod']
G = {k: typ == k for k in 'EMN'}
z = lambda v: (v - v.mean()) / v.std(ddof=1)
ld = np.log(S['D'][o, d])
Bd, knots = ns_basis(ld, 4)
inter = np.column_stack([((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')])
Xg = np.column_stack([Bd, z(np.log(pop)[d]), z(np.log1p(nod.jobs_kc_residents.values.astype(float))[d])])

od = pd.read_csv(SG + '/dewey/derived/np_kc_od_tract2010_2019_total.csv', dtype={'home_tract10': str, 'dest_tract10': str})
pos = {g: i for i, g in enumerate(ids)}
od = od[od.home_tract10.isin(pos) & od.dest_tract10.isin(pos)]
V = np.zeros((n, n))
V[od.home_tract10.map(pos).values, od.dest_tract10.map(pos).values] = od.visitors.values
sources = {'SafeGraph': S['Th'], 'Advan': V / V.sum(1, keepdims=True)}
res = {}
for name, M in sources.items():
    y = M[o, d]
    R = np.bincount(o, weights=y, minlength=n)
    away = np.bincount(o, weights=y * pi[d], minlength=n) / R
    s = y / R[o]                                            # away-from-home shares
    # gravity benchmark of the main text, refitted to this source
    beta, mu, *_ = ppml_fe(s, Xg, [(o, n)])
    q = mu / np.bincount(o, weights=mu, minlength=n)[o]
    grav = np.bincount(o, weights=q * pi[d], minlength=n)
    # margin-preserving counterfactual with the association removed
    Cm = np.bincount(d, weights=y, minlength=n)
    bt, *_ = ppml_fe(y, np.column_stack([inter, Bd]), [(o, n), (d, n)])
    Wc = ipf(np.exp(Bd @ bt[4:]), R, Cm, o, d, n)
    cf = np.bincount(o, weights=Wc * pi[d], minlength=n) / np.bincount(o, weights=Wc, minlength=n)
    r = {'gap': county_gap(away, fb, pop), 'gap_grav': county_gap(grav, fb, pop), 'gap_cf': county_gap(cf, fb, pop),
         'EN': 100 * (away[G['E']].mean() - away[G['N']].mean()), 'psi_EN_a2': float(bt[0])}
    r['excess_grav'] = r['gap'] - r['gap_grav']
    r['excess_cf'] = r['gap'] - r['gap_cf']
    for k in 'EMN':
        r['dep_grav_' + k] = 100 * (away - grav)[G[k]].mean()
        r['dep_cf_' + k] = 100 * (away - cf)[G[k]].mean()
    if name == 'SafeGraph':
        r['check_grav_vs_main'] = float(np.abs(grav - S['bm'].gravity_out.values).max())
        r['check_away'] = float(np.abs(away - S['ex'].away.values).max())
    else:
        r['check_away_vs_np_away'] = float(np.abs(away - S['ex'].np_away.values).max())
    res[name] = r
    print(name, {k: round(v, 3) for k, v in r.items()})
json.dump(res, open(OUT + '/out_advan.json', 'w'), indent=1)
