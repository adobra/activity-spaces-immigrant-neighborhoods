"""p2_spatial_bootstrap.py - intervals that allow for spatial dependence between tracts.

Spatial block (vertex) bootstrap: the 397 tracts are grouped into K contiguous clusters by k-means on their
coordinates. Each replicate draws K clusters with replacement and keeps every tract of the drawn clusters, as a
separate copy if a cluster is drawn more than once.
  * Network association: the PPML gravity model with the type interactions and the distance spline (S2 Table A, (b))
    is refitted on all ordered pairs of distinct tracts among the copies, with a fixed effect for every copy as origin
    and as destination: psi_EN, psi_MN, psi_EM.
  * Tract-level measures (county gap away from home, its excess over the main gravity benchmark and over the
    margin-preserving counterfactual, enclave-native differences, and departures by type) are recomputed over the
    drawn tracts, with each tract's values held at their full-data estimates.
Run: python3 p2_spatial_bootstrap.py K B SEED OUT_JSON
"""
import json
import sys
import time

import numpy as np
from sklearn.cluster import KMeans

from p2_common import PROJ, load, county_gap, ipf, ppml_fe, ns_basis

K, B, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
S = load()
n, o, d, Th, typ, pi, pop, fb = S['n'], S['o'], S['d'], S['Th'], S['typ'], S['pi'], S['pop'], S['fb']
from tract_points import tiger_points                    # noqa: E402
pts = tiger_points(PROJ + '/Data/tiger/tl_2019_53_tract.zip').loc[S['ids']]
xy = np.column_stack([pts.lon.values * np.cos(np.radians(47.5)), pts.lat.values])
lab = KMeans(n_clusters=K, n_init=20, random_state=SEED).fit_predict(xy)
members = [np.nonzero(lab == c)[0] for c in range(K)]

# full-data tract values
y = Th[o, d]
R = np.bincount(o, weights=y, minlength=n)
Cm = np.bincount(d, weights=y, minlength=n)
ld_all = np.log(S['D'][o, d])
_, knots = ns_basis(ld_all, 4)
Bd, _ = ns_basis(ld_all, 4, knots=knots)
inter = np.column_stack([((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')])
beta, mu, Xt, it = ppml_fe(y, np.column_stack([inter, Bd]), [(o, n), (d, n)])
Wc = ipf(np.exp(Bd @ beta[4:]), R, Cm, o, d, n)
rs = np.bincount(o, weights=Wc, minlength=n)
cf_out = np.bincount(o, weights=Wc * pi[d], minlength=n) / rs
obs_out = np.bincount(o, weights=y * pi[d], minlength=n) / R
grav = S['bm'].gravity_out.values


def tract_stats(idx):
    f, p = fb[idx], pop[idx]
    t = typ[idx]
    r = {'gap_obs': county_gap(obs_out[idx], f, p), 'gap_grav': county_gap(grav[idx], f, p),
         'gap_cf': county_gap(cf_out[idx], f, p)}
    r['excess_grav'] = r['gap_obs'] - r['gap_grav']
    r['excess_cf'] = r['gap_obs'] - r['gap_cf']
    for k in 'EN':
        m = t == k
        r['dep_grav_' + k] = 100 * (obs_out[idx][m] - grav[idx][m]).mean()
        r['dep_cf_' + k] = 100 * (obs_out[idx][m] - cf_out[idx][m]).mean()
    r['EN_obs'] = 100 * (obs_out[idx][t == 'E'].mean() - obs_out[idx][t == 'N'].mean())
    return r


def psi_fit(idx):
    m = len(idx)
    a, b = np.nonzero(~np.eye(m, dtype=bool))
    keep = idx[a] != idx[b]
    a, b = a[keep], b[keep]
    ya = Th[idx[a], idx[b]]
    ta, tb = typ[idx[a]], typ[idx[b]]
    X = np.column_stack([((ta == k[0]) & (tb == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')] +
                        [ns_basis(np.log(S['D'][idx[a], idx[b]]), 4, knots=knots)[0]])
    bt, *_ = ppml_fe(ya, X, [(a, m), (b, m)])
    return {'psi_EN': bt[0], 'psi_MN': bt[3], 'psi_EM': bt[0] + bt[3] - bt[1] - bt[2]}


full = tract_stats(np.arange(n)) | {'psi_EN': beta[0], 'psi_MN': beta[3], 'psi_EM': beta[0] + beta[3] - beta[1] - beta[2]}
rng = np.random.default_rng(SEED)
reps = []
t0 = time.time()
for r_ in range(B):
    draw = rng.integers(0, K, K)
    idx = np.concatenate([members[c] for c in draw])
    rec = tract_stats(idx)
    rec |= psi_fit(idx)
    reps.append(rec)
    if (r_ + 1) % 10 == 0:
        print('%d replicates, %.0f s' % (r_ + 1, time.time() - t0), flush=True)
        json.dump({'K': K, 'B': r_ + 1, 'full': full, 'reps': reps}, open(OUT, 'w'))
json.dump({'K': K, 'B': B, 'full': full, 'reps': reps}, open(OUT, 'w'))
keys = list(full)
for k in keys:
    v = np.array([r[k] for r in reps])
    print('%-14s %8.3f  95%% interval %8.3f %8.3f' % (k, full[k], np.quantile(v, .025), np.quantile(v, .975)))
