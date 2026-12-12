"""p2_race_boot.py - nativity and racial and ethnic composition estimated jointly, with intervals
from the spatial block bootstrap of p2_spatial_bootstrap.py.

PPML of the relational strengths of ordered pairs of different tracts with origin and destination fixed effects, the
distance spline and log(1 + commuters), and, in place of the types of pairs, the absolute difference between the
foreign-born shares of the two tracts and their racial and ethnic dissimilarity (S2 Table A, (g)), both standardized.
Run: python3 p2_race_boot.py K B SEED OUT_JSON
"""
import json
import sys

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

from p2_common import U, PROJ, load, ppml_fe, ns_basis

K, B, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
S = load()
n, o, d, Th, pi, ids = S['n'], S['o'], S['d'], S['Th'], S['pi'], S['ids']
r3 = pd.read_csv(U + '/Data/acs/B03002_acs5_2019_tracts_53033.csv', dtype={'GEOID': str}).set_index('GEOID').loc[ids]
tot = r3.B03002_001E.values.astype(float)
grp = [r3.B03002_003E.values, r3.B03002_004E.values, r3.B03002_006E.values, r3.B03002_012E.values]
grp.append(tot - sum(grp))
SH = np.column_stack([np.asarray(v, float) / tot for v in grp])
from tract_points import tiger_points                    # noqa: E402
pts = tiger_points(PROJ + '/Data/tiger/tl_2019_53_tract.zip').loc[ids]
xy = np.column_stack([pts.lon.values * np.cos(np.radians(47.5)), pts.lat.values])
lab = KMeans(n_clusters=K, n_init=20, random_state=SEED).fit_predict(xy)
members = [np.nonzero(lab == c)[0] for c in range(K)]
_, knots = ns_basis(np.log(S['D'][o, d]), 4)


def fit(idx):
    m = len(idx)
    a, b = np.nonzero(~np.eye(m, dtype=bool))
    keep = idx[a] != idx[b]
    a, b = a[keep], b[keep]
    ia, ib = idx[a], idx[b]
    dpi = np.abs(pi[ia] - pi[ib])
    drace = 0.5 * np.abs(SH[ia] - SH[ib]).sum(1)
    zz = lambda v: (v - v.mean()) / v.std()
    X = np.column_stack([zz(dpi), zz(drace), ns_basis(np.log(S['D'][ia, ib]), 4, knots=knots)[0],
                         zz(np.log1p(S['C'][ia, ib]))])
    bt, *_ = ppml_fe(Th[ia, ib], X, [(a, m), (b, m)])
    return {'foreign_born_difference': bt[0], 'racial_ethnic_dissimilarity': bt[1]}


full = fit(np.arange(n))
rng = np.random.default_rng(SEED)
reps = []
for r_ in range(B):
    draw = rng.integers(0, K, K)
    reps.append(fit(np.concatenate([members[c] for c in draw])))
    if (r_ + 1) % 10 == 0:
        json.dump({'full': full, 'reps': reps}, open(OUT, 'w'))
        print(r_ + 1, flush=True)
json.dump({'full': full, 'reps': reps}, open(OUT, 'w'))
for k in full:
    v = np.array([r[k] for r in reps])
    print('%-28s %7.3f  95%% interval %7.3f %7.3f' % (k, full[k], np.quantile(v, .025), np.quantile(v, .975)))
v = np.array([[r['foreign_born_difference'], r['racial_ethnic_dissimilarity']] for r in reps])
print('correlation of the two estimates across replicates %.2f' % np.corrcoef(v.T)[0, 1])
