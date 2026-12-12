"""p2_pn.py - main results recomputed from relational strengths built with other allocations of the time between
pings: midpoint, left and right allocation of short intervals between tracts, the neighbor-consistency
adjustment, and CPT time by period of the day and week. Tract-level aggregates only (pn_combined.npz)."""
import json, sys
import numpy as np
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

P = np.load(SG + '/derived/safegraph_pings/pn_combined.npz')
geo = list(P['geoids'])
ix = np.array([geo.index(g) for g in ids])


def theta(name):
    M = P['theta_' + name][np.ix_(ix, ix)]
    return M / M.sum(1, keepdims=True)


def analyze(M, label):
    y = M[o, d]
    R = np.bincount(o, weights=y, minlength=n)
    away = np.bincount(o, weights=y * pi[d], minlength=n) / R
    s = y / R[o]
    beta, mu, *_ = ppml_fe(s, Xg, [(o, n)])
    q = mu / np.bincount(o, weights=mu, minlength=n)[o]
    grav = np.bincount(o, weights=q * pi[d], minlength=n)
    Cm = np.bincount(d, weights=y, minlength=n)
    bt, *_ = ppml_fe(y, np.column_stack([inter, Bd]), [(o, n), (d, n)])
    Wc = ipf(np.exp(Bd @ bt[4:]), R, Cm, o, d, n)
    cf = np.bincount(o, weights=Wc * pi[d], minlength=n) / np.bincount(o, weights=Wc, minlength=n)
    home = np.diag(M)
    # exposure over all time, as in the main text: home share times residential composition plus away share times away
    allt = home * pi + (1 - home) * away
    r = {'home_E': 100 * home[G['E']].mean(), 'home_M': 100 * home[G['M']].mean(), 'home_N': 100 * home[G['N']].mean(),
         'home_all': 100 * home.mean(),
         'away_E': 100 * away[G['E']].mean(), 'away_M': 100 * away[G['M']].mean(), 'away_N': 100 * away[G['N']].mean(),
         'EN': 100 * (away[G['E']].mean() - away[G['N']].mean()),
         'gap_away': county_gap(away, fb, pop), 'gap_all': county_gap(allt, fb, pop),
         'gap_grav': county_gap(grav, fb, pop), 'gap_cf': county_gap(cf, fb, pop), 'psi_EN': float(bt[0])}
    r['excess_grav'] = r['gap_away'] - r['gap_grav']
    r['excess_cf'] = r['gap_away'] - r['gap_cf']
    for k in 'EMN':
        r['dep_grav_' + k] = 100 * (away - grav)[G[k]].mean()
        r['dep_cf_' + k] = 100 * (away - cf)[G[k]].mean()
    return r, away


Th0 = S['Th']
res = {}
base, away0 = analyze(Th0, 'main')
res['main'] = base
chk = theta('cpt')
res['check_cpt_vs_main_maxabs'] = float(np.abs(chk - Th0).max())
for name in ['mid', 'left', 'right', 'adj', 'p0', 'p1', 'p2', 'p3']:
    M = theta(name)
    r, away = analyze(M, name)
    # total variation distance (half l1) between the variant and the main relational strengths, per origin tract
    tv = 0.5 * np.abs(M - Th0).sum(1)
    A0 = Th0 * (1 - np.eye(n)); A0 /= A0.sum(1, keepdims=True)
    A1 = M * (1 - np.eye(n)); A1 /= A1.sum(1, keepdims=True)
    tva = 0.5 * np.abs(A1 - A0).sum(1)
    r.update(tv_mean=100 * tv.mean(), tv_max=100 * tv.max(), tv_away_mean=100 * tva.mean(),
             corr_away=float(np.corrcoef(away, away0)[0, 1]),
             devices=int(P['devices_' + name][ix].sum()), min_devices_tract=int(P['devices_' + name][ix].min()))
    res[name] = r
devs = P['devices_cpt'][ix]
res['outside'] = {'mean_device_share': float(np.average(P['out_share'][ix], weights=devs)),
                  'by_type': {k: float(100 * np.average(P['out_share'][ix][G[k]], weights=devs[G[k]])) for k in 'EMN'}}
res['boundary'] = {'safe_share': float(np.average(P['safe_share'][ix], weights=devs)),
                   'pi_bound': float(np.average(P['pi_share'][ix], weights=devs)),
                   'trans_share': float(np.average(P['trans_share'][ix], weights=devs)),
                   'safe_by_type': {k: float(100 * np.average(P['safe_share'][ix][G[k]], weights=devs[G[k]])) for k in 'EMN'},
                   'pi_by_type': {k: float(100 * np.average(P['pi_share'][ix][G[k]], weights=devs[G[k]])) for k in 'EMN'}}
json.dump(res, open(OUT + '/out_pn.json', 'w'), indent=1)
for k, v in res.items():
    if isinstance(v, dict):
        print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items()})
    else:
        print(k, v)
