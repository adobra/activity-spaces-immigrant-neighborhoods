"""p2_periods_boot.py - spatial block bootstrap (K = 40 clusters of tracts) for the measures by period of the day and
week: county gap away from home, its excess over the gravity benchmark and over the margin-preserving counterfactual
(each fitted to that period's relational strengths), the enclave-native difference, and the differences between
periods. psi_EN is refitted in every replicate for weekday working hours (p0) and weekend days (p2).
Run: python3 p2_periods_boot.py B SEED OUT_JSON"""
import json, sys, time
import numpy as np
from sklearn.cluster import KMeans
from p2_common import PROJ, SG, load, county_gap, ipf, ppml_fe, ns_basis
from tract_points import tiger_points

B, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
K = 40
S = load()
n, o, d, typ, pi, pop, fb, ids, nod = S['n'], S['o'], S['d'], S['typ'], S['pi'], S['pop'], S['fb'], S['ids'], S['nod']
pts = tiger_points(PROJ + '/Data/tiger/tl_2019_53_tract.zip').loc[ids]
xy = np.column_stack([pts.lon.values * np.cos(np.radians(47.5)), pts.lat.values])
lab = KMeans(n_clusters=K, n_init=20, random_state=7).fit_predict(xy)
members = [np.nonzero(lab == c)[0] for c in range(K)]
z = lambda v: (v - v.mean()) / v.std(ddof=1)
ld = np.log(S['D'][o, d])
_, knots = ns_basis(ld, 4)
Bd, _ = ns_basis(ld, 4, knots=knots)
inter = np.column_stack([((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')])
Xg = np.column_stack([Bd, z(np.log(pop)[d]), z(np.log1p(nod.jobs_kc_residents.values.astype(float))[d])])
P = np.load(SG + '/derived/safegraph_pings/pn_combined.npz')
geo = list(P['geoids']); ix = np.array([geo.index(g) for g in ids])
TH = {}
for name in ['p0', 'p1', 'p2', 'p3']:
    M = P['theta_' + name][np.ix_(ix, ix)]; TH[name] = M / M.sum(1, keepdims=True)
TH['all'] = S['Th']
V = {}
for name, M in TH.items():
    y = M[o, d]
    R = np.bincount(o, weights=y, minlength=n)
    away = np.bincount(o, weights=y * pi[d], minlength=n) / R
    beta, mu, *_ = ppml_fe(y / R[o], Xg, [(o, n)])
    q = mu / np.bincount(o, weights=mu, minlength=n)[o]
    grav = np.bincount(o, weights=q * pi[d], minlength=n)
    Cm = np.bincount(d, weights=y, minlength=n)
    bt, *_ = ppml_fe(y, np.column_stack([inter, Bd]), [(o, n), (d, n)])
    Wc = ipf(np.exp(Bd @ bt[4:]), R, Cm, o, d, n)
    cf = np.bincount(o, weights=Wc * pi[d], minlength=n) / np.bincount(o, weights=Wc, minlength=n)
    V[name] = dict(away=away, grav=grav, cf=cf, psi=float(bt[0]))


def stats(idx):
    f, p, t = fb[idx], pop[idx], typ[idx]
    r = {}
    for name, v in V.items():
        g = county_gap(v['away'][idx], f, p)
        r[name + '_gap'] = g
        r[name + '_excess_grav'] = g - county_gap(v['grav'][idx], f, p)
        r[name + '_excess_cf'] = g - county_gap(v['cf'][idx], f, p)
        r[name + '_EN'] = 100 * (v['away'][idx][t == 'E'].mean() - v['away'][idx][t == 'N'].mean())
        r[name + '_depN_grav'] = 100 * (v['away'][idx] - v['grav'][idx])[t == 'N'].mean()
    for a, b in (('p2', 'p0'), ('p1', 'p0'), ('p3', 'p0'), ('p2', 'p1')):
        for m in ('gap', 'excess_grav', 'excess_cf', 'EN'):
            r['%s-%s_%s' % (a, b, m)] = r['%s_%s' % (a, m)] - r['%s_%s' % (b, m)]
    return r


def psi_fit(idx, M):
    m = len(idx)
    a, b = np.nonzero(~np.eye(m, dtype=bool))
    keep = idx[a] != idx[b]; a, b = a[keep], b[keep]
    ta, tb = typ[idx[a]], typ[idx[b]]
    X = np.column_stack([((ta == k[0]) & (tb == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')] +
                        [ns_basis(np.log(S['D'][idx[a], idx[b]]), 4, knots=knots)[0]])
    bt, *_ = ppml_fe(M[idx[a], idx[b]], X, [(a, m), (b, m)])
    return float(bt[0])


full = stats(np.arange(n))
for name in V:
    full[name + '_psi'] = V[name]['psi']
full['p2-p0_psi'] = V['p2']['psi'] - V['p0']['psi']
rng = np.random.default_rng(SEED)
reps = []; t0 = time.time()
for r_ in range(B):
    draw = rng.integers(0, K, K)
    idx = np.concatenate([members[c] for c in draw])
    rec = stats(idx)
    p0 = psi_fit(idx, TH['p0']); p2 = psi_fit(idx, TH['p2'])
    rec.update({'p0_psi': p0, 'p2_psi': p2, 'p2-p0_psi': p2 - p0})
    reps.append(rec)
    if (r_ + 1) % 10 == 0:
        print('%d replicates, %.0f s' % (r_ + 1, time.time() - t0), flush=True)
        json.dump({'K': K, 'B': r_ + 1, 'full': full, 'reps': reps}, open(OUT, 'w'))
json.dump({'K': K, 'B': B, 'full': full, 'reps': reps}, open(OUT, 'w'))
for k in full:
    if k in reps[0]:
        v = np.array([r[k] for r in reps])
        print('%-22s %8.3f  95%% interval %8.3f %8.3f' % (k, full[k], np.quantile(v, .025), np.quantile(v, .975)))
