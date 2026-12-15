"""review5_tobit_fe.py - tobit model of the outcome of the network regression, y = max(log(theta / 1e-6), 0), with fixed
effects for origin and destination tracts, fitted by maximum likelihood (EM), for the adjusted specification (types of
pairs, log distance, log commuting) and the race-adjusted one (plus racial and ethnic dissimilarity), on all tracts and
with the tracts of each of the 40 spatial clusters left out (delete-one-cluster jackknife). Characteristics of the
destination are absorbed by the destination fixed effects. Tract-pair aggregates only.
Run with PROJECT_DIR and SAFEGRAPH_DIR set (see the README):
  python3 code/review5/review5_tobit_fe.py 4 $PROJECT_DIR/Analysis/sensitivity/review5/tobit_fe_jk.json"""
import json, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.stats import norm
WORKERS, OUT = int(sys.argv[1]), sys.argv[2]
import os
PROJECT = os.environ.get('R5_PROJECT', os.environ.get('PROJECT_DIR', os.getcwd()))
INP = os.path.join(PROJECT, 'Analysis', 'sensitivity', 'review5', 'inputs')
SG = os.environ.get('SG_DATA', os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data')))
trk = pd.read_csv(INP + '/tracts_review5.csv', dtype={'tract10': str})
ids = list(trk.tract10); n = len(ids); pos = {g: i for i, g in enumerate(ids)}
T = pd.read_csv(SG + '/derived/ame/theta_397.csv', dtype={'home_tract10': str}).set_index('home_tract10')
T.columns = T.columns.astype(str); th = T.loc[ids, ids].values
dy = pd.read_csv(INP + '/dyads_review5.csv.gz', dtype={'home_tract10': str, 'dest_tract10': str})
O = dy.home_tract10.map(pos).values; D = dy.dest_tract10.map(pos).values
typ = trk.type.values
Y = np.maximum(np.log(np.maximum(th[O, D], 1e-300) / 1e-6), 0)
z = lambda v: (v - v.mean()) / v.std(ddof=1)
X = {'dist': z(np.log(np.maximum(dy.dist_km.values, 0.1))), 'comm': z(np.log1p(dy.commuters.values)), 'race': z(dy.race_diss.values)}
for k in ('E2E', 'E2M', 'M2E', 'M2M'):
    X[k] = ((typ[O] == k[0]) & (typ[D] == k[2])).astype(float)
SPECS = {'adj': ['E2E', 'E2M', 'M2E', 'M2M', 'dist', 'comm'], 'race': ['E2E', 'E2M', 'M2E', 'M2M', 'dist', 'comm', 'race']}
cl = trk.k40.values

def fit(args):
    spec, drop = args
    keep = np.ones(len(Y), bool) if drop is None else (cl[O] != drop) & (cl[D] != drop)
    o, d, y = O[keep], D[keep], Y[keep]
    oo = np.unique(o, return_inverse=True)[1]; dd = np.unique(d, return_inverse=True)[1]
    no, nd = oo.max() + 1, dd.max() + 1
    cno, cnd = np.bincount(oo, minlength=no), np.bincount(dd, minlength=nd)
    def demean(V):
        V = V.copy()
        for _ in range(1000):
            r = np.zeros((no, V.shape[1])); np.add.at(r, oo, V); r /= cno[:, None]; V -= r[oo]
            c = np.zeros((nd, V.shape[1])); np.add.at(c, dd, V); c /= cnd[:, None]; V -= c[dd]
            if max(np.abs(r).max(), np.abs(c).max()) < 1e-9:
                break
        return V
    cols = SPECS[spec]
    Xm = np.column_stack([X[c][keep] for c in cols])
    cens = y == 0
    ystar = y.copy(); s2 = y.var(); bold = None
    for it in range(300):
        M = demean(np.column_stack([ystar, Xm]))
        b, *_ = np.linalg.lstsq(M[:, 1:], M[:, 0], rcond=None)
        mu = ystar - (M[:, 0] - M[:, 1:] @ b)
        s = np.sqrt(s2); a = -mu / s
        lam = norm.pdf(a) / np.maximum(norm.cdf(a), 1e-300)
        ystar = np.where(cens, mu - s * lam, y)
        vz = s2 * (1 - a * lam - lam ** 2)
        s2 = (np.sum((ystar - mu) ** 2) + np.sum(vz[cens])) / len(y)
        if bold is not None and np.abs(b - bold).max() < 1e-7:
            break
        bold = b
    bb = dict(zip(cols, b.tolist()))
    return dict(spec=spec, drop=None if drop is None else int(drop), psi_EN=bb['E2E'], psi_MN=bb['M2M'],
                psi_EM=bb['E2E'] + bb['M2M'] - bb['E2M'] - bb['M2E'], dist=bb['dist'], comm=bb['comm'],
                race=bb.get('race'), sigma2=float(s2), iterations=it + 1)

if __name__ == '__main__':
    jobs = [(s, None) for s in SPECS] + [(s, g) for s in SPECS for g in range(40)]
    res = []
    with Pool(WORKERS) as p:
        for r in p.imap_unordered(fit, jobs):
            res.append(r); print(r['spec'], r['drop'], round(r['psi_EN'], 4), r['iterations'], flush=True)
            json.dump(res, open(OUT, 'w'))
    json.dump(res, open(OUT, 'w'), indent=0)
