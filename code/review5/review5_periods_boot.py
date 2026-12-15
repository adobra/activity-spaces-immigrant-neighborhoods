"""periods_boot.py - spatial block bootstrap of the measures by period of the day and week (S2 Table U), with the
benchmarks refitted in every replicate, as in the bootstrap of S2 Table Q (review5_tract.R).

For every period (weekday working hours p0, weekday evenings p1, weekends p2, nights p3) and for all hours:
  * gravity benchmark of time away from home: PPML of the shares of time away from home on the distance spline, the
    log population and log(1 + jobs) of the destination, with origin fixed effects; predicted for every drawn origin
    over all destinations;
  * margin-preserving benchmark: the gravity model with distance (types of pairs and the distance spline, origin and
    destination fixed effects) gives the distance decay, which is scaled to the full-data margins of the period;
  * the log odds ratio of enclave and native tracts in the gravity model with distance.
Measures are averaged over the drawn tracts, as in review5_tract.R. Clusters: k40 of tracts_review5.csv (k-means,
random_state 7). Tract-level and tract-pair aggregates only.
Run: python3 periods_boot.py B WORKERS SEED OUT_JSON
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
import os
PROJECT = os.environ.get('R5_PROJECT', os.environ.get('PROJECT_DIR', os.getcwd()))
INP = os.environ.get('R5_INPUTS', os.path.join(PROJECT, 'Analysis', 'sensitivity', 'review5', 'inputs'))
SG = os.environ.get('SG_DATA', os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data')))

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # code/
from ppml_gravity import ppml_fe  # noqa: E402

B, WORKERS, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]

trk = pd.read_csv(INP + '/tracts_review5.csv', dtype={'tract10': str, 'type': str, 'income_q': str})
ids = list(trk.tract10)
n = len(ids)
typ = trk.type.values
pi = trk.pi.values.astype(float)
pop = trk['pop'].values.astype(float)
fb = trk.fb.values.astype(float)
nb = pop - fb
offd = ~np.eye(n, dtype=bool)

T = pd.read_csv(SG + '/derived/ame/theta_397.csv', dtype={'home_tract10': str}).set_index('home_tract10')
T.columns = T.columns.astype(str)
Th_all = T.loc[ids, ids].values
P = np.load(SG + '/derived/safegraph_pings/pn_combined.npz')
geo = [str(g) for g in P['geoids']]
ix = np.array([geo.index(g) for g in ids])
TH = {'all': Th_all / Th_all.sum(1, keepdims=True)}
for p in ('p0', 'p1', 'p2', 'p3'):
    M = P['theta_' + p][np.ix_(ix, ix)].astype(float)
    TH[p] = M / M.sum(1, keepdims=True)
AW = {}
for k, M in TH.items():
    A = M * offd
    AW[k] = A / A.sum(1, keepdims=True)
OBS = {k: AW[k] @ pi for k in TH}
MARG = {k: ((TH[k] * offd).sum(1), (TH[k] * offd).sum(0)) for k in TH}

dy = pd.read_csv(INP + '/dyads_review5.csv.gz', dtype={'home_tract10': str, 'dest_tract10': str})
pos = {g: i for i, g in enumerate(ids)}
oi = dy.home_tract10.map(pos).values
di = dy.dest_tract10.map(pos).values
DIST = np.zeros((n, n))
DIST[oi, di] = dy.dist_km.values

# natural cubic spline of log distance with df = 4 on the full-data pairs (knots at quantiles); fixed basis matrices
ld = np.log(DIST[offd])
knots = np.quantile(ld, np.linspace(0, 1, 5))
lo, hi = knots[0], knots[-1]


def _d(x, j):
    return (np.maximum(x - knots[j], 0) ** 3 - np.maximum(x - hi, 0) ** 3) / (hi - knots[j])


cols = [ld - lo] + [_d(ld, j) - _d(ld, 3) for j in range(3)]
Bm = np.column_stack(cols)
Bm = (Bm - Bm.mean(0)) / Bm.std(0)
NS = []
for j in range(4):
    M = np.zeros((n, n))
    M[offd] = Bm[:, j]
    NS.append(M)
LPOP = np.tile(np.log(pop), (n, 1))
LJOBS = np.tile(np.log1p(trk.jobs.values.astype(float)), (n, 1))
GRAV_X = NS + [LPOP, LJOBS]
INTER = []
for k in ('E2E', 'E2M', 'M2E', 'M2M'):
    M = np.outer(typ == k[0], typ == k[2]).astype(float)
    M[~offd] = 0
    INTER.append(M)

START = {}
STORE = False
members = [np.nonzero(trk.k40.values == c)[0] for c in range(40)]


def ipf(W0, R, C, maxit=5000, tol=1e-12):
    a = np.ones(n)
    b = np.ones(n)
    for _ in range(maxit):
        rs = (W0 @ b) * a
        a *= np.where(rs > 0, R / rs, 1)
        cs = (W0.T @ a) * b
        b *= np.where(cs > 0, C / cs, 1)
        if np.abs((W0 @ b) * a - R).max() < tol:
            break
    return W0 * np.outer(a, b)


def fit_oneway(Y, X, mask, beta0=None, tol=1e-11, maxit=100):
    """PPML with origin fixed effects on m x m arrays (rows: origins). Origin effects are profiled out, so the
    estimating equations are those of a multinomial logit over the destinations of each origin. Newton steps with
    step halving on the profile log-likelihood."""
    p = X.shape[0]
    beta = np.zeros(p) if beta0 is None else beta0.copy()
    Yr = Y.sum(1)

    def probs(bv):
        Eta = np.where(mask, np.tensordot(bv, X, 1), -np.inf)
        Eta -= Eta.max(1, keepdims=True)
        Pm = np.exp(Eta)
        s = Pm.sum(1, keepdims=True)
        ll = float((Y * np.where(mask, Eta - np.log(s), 0)).sum())
        return Pm / s, ll

    Pm, ll = probs(beta)
    for _ in range(maxit):
        g = np.einsum('pab,ab->p', X, Y - Yr[:, None] * Pm)
        Xbar = np.einsum('pab,ab->pa', X, Pm)
        H = np.einsum('pab,qab,ab->pq', X, X, Yr[:, None] * Pm, optimize=True) - np.einsum('a,pa,qa->pq', Yr, Xbar, Xbar)
        step = np.linalg.solve(H, g)
        s = 1.0
        while True:
            P2, ll2 = probs(beta + s * step)
            if ll2 >= ll - 1e-12 * abs(ll) or s < 1e-6:
                break
            s /= 2
        beta = beta + s * step
        Pm, ll = P2, ll2
        if np.abs(s * step).max() < tol:
            break
    return beta


def ipf_m(W0, R, C, a=None, b=None, maxit=10000, tol=1e-13):
    m = W0.shape[0]
    a = np.ones(m) if a is None else a
    b = np.ones(m) if b is None else b
    for _ in range(maxit):
        rs = (W0 @ b) * a
        a = a * np.where(rs > 0, R / np.where(rs > 0, rs, 1), 1)
        cs = (W0.T @ a) * b
        b = b * np.where(cs > 0, C / np.where(cs > 0, cs, 1), 1)
        if np.abs((W0 @ b) * a - R).max() < tol * max(R.max(), 1e-300):
            break
    return a, b


def demean2(X, w, tol=1e-10, maxit=2000):
    """Weighted within transformation of the p x m x m array X for row and column effects (weights w, m x m)."""
    V = X.copy()
    sr = w.sum(1)
    sc = w.sum(0)
    sr = np.where(sr > 0, sr, 1)
    sc = np.where(sc > 0, sc, 1)
    for _ in range(maxit):
        r = np.einsum('pab,ab->pa', V, w) / sr
        V -= r[:, :, None]
        c = np.einsum('pab,ab->pb', V, w) / sc
        V -= c[:, None, :]
        if max(np.abs(r).max(), np.abs(c).max()) < tol:
            break
    return V


def fit_twoway(Y, X, mask, beta0=None, tol=1e-10, maxit=100):
    """PPML with origin and destination fixed effects on m x m arrays: the effects are profiled out by scaling rows
    and columns to the observed margins, and the coefficients are found by Newton steps with step halving."""
    p = X.shape[0]
    beta = np.zeros(p) if beta0 is None else beta0.copy()
    R, C = Y.sum(1), Y.sum(0)
    pos = Y > 0

    def mu_of(bv, a=None, b=None):
        Eta = np.tensordot(bv, X, 1)
        W0 = np.where(mask, np.exp(Eta - Eta[mask].max()), 0.0)
        a, b = ipf_m(W0, R, C, a, b)
        Mu = W0 * np.outer(a, b)
        ll = float((Y[pos] * np.log(Mu[pos])).sum())
        return Mu, ll, a, b

    Mu, ll, a, b = mu_of(beta)
    for _ in range(maxit):
        g = np.einsum('pab,ab->p', X, Y - Mu)
        Xt = demean2(X, Mu)
        H = np.einsum('pab,qab,ab->pq', Xt, Xt, Mu, optimize=True)
        step = np.linalg.solve(H, g)
        s = 1.0
        while True:
            Mu2, ll2, a2, b2 = mu_of(beta + s * step)
            if ll2 >= ll - 1e-12 * abs(ll) or s < 1e-6:
                break
            s /= 2
        beta = beta + s * step
        Mu, ll, a, b = Mu2, ll2, a2, b2
        if np.abs(s * step).max() < tol:
            break
    return beta


def gap(E, idx):
    return 100 * ((fb[idx] * E[idx]).sum() / fb[idx].sum() - (nb[idx] * E[idx]).sum() / nb[idx].sum())


def stats_for(idx):
    m = len(idx)
    mask = idx[:, None] != idx[None, :]
    Xg = np.stack([M[np.ix_(idx, idx)] for M in GRAV_X]) * mask
    Xb = np.stack([M[np.ix_(idx, idx)] for M in INTER + NS]) * mask
    t = typ[idx]
    res = {}
    for k in TH:
        Ya = AW[k][np.ix_(idx, idx)] * mask
        bg = fit_oneway(Ya, Xg, mask, START.get(('g', k)))
        Eta = sum(c * M for c, M in zip(bg, GRAV_X))
        Eta = np.where(offd, Eta, -np.inf)
        Eta = Eta - Eta.max(1, keepdims=True)
        Q = np.exp(Eta)
        Eg = (Q / Q.sum(1, keepdims=True)) @ pi
        Yt = TH[k][np.ix_(idx, idx)] * mask
        bb = fit_twoway(Yt, Xb, mask, START.get(('b', k)))
        Eta = sum(c * M for c, M in zip(bb[4:], NS))
        W0 = np.exp(Eta - Eta[offd].max()) * offd
        W = ipf(W0, *MARG[k])
        Em = (W / W.sum(1, keepdims=True)) @ pi
        o = OBS[k]
        g = gap(o, idx)
        res[k + '_gap'] = g
        res[k + '_excess_grav'] = g - gap(Eg, idx)
        res[k + '_excess_mp'] = g - gap(Em, idx)
        res[k + '_EN'] = 100 * (o[idx][t == 'E'].mean() - o[idx][t == 'N'].mean())
        res[k + '_depE_grav'] = 100 * (o - Eg)[idx][t == 'E'].mean()
        res[k + '_depN_grav'] = 100 * (o - Eg)[idx][t == 'N'].mean()
        res[k + '_psi'] = float(bb[0])
        if STORE:
            START[('g', k)] = bg
            START[('b', k)] = bb
    for x, y in (('p1', 'p0'), ('p2', 'p0'), ('p3', 'p0'), ('p2', 'p1')):
        for s in ('gap', 'excess_grav', 'excess_mp', 'EN', 'psi'):
            res['%s-%s_%s' % (x, y, s)] = res['%s_%s' % (x, s)] - res['%s_%s' % (y, s)]
    return res


def one(draw):
    idx = np.concatenate([members[c] for c in draw])
    try:
        return stats_for(idx)
    except Exception as e:  # noqa: BLE001
        return {'error': str(e)}


if __name__ == '__main__':
    t0 = time.time()
    STORE = True
    full = stats_for(np.arange(n))
    STORE = False
    print('full data in %.1f s' % (time.time() - t0), flush=True)
    for k in ('all_gap', 'all_excess_grav', 'all_excess_mp', 'all_EN', 'all_depE_grav', 'all_depN_grav', 'all_psi',
              'p0_gap', 'p2_gap', 'p0_excess_grav', 'p2_excess_grav', 'p0_psi', 'p2_psi'):
        print('%-18s %8.4f' % (k, full[k]), flush=True)
    rng = np.random.default_rng(SEED)
    draws = rng.integers(0, 40, (B, 40))
    reps = []
    with Pool(WORKERS) as pool:
        for r, rec in enumerate(pool.imap(one, list(draws), chunksize=1)):
            reps.append(rec)
            if (r + 1) % 20 == 0:
                print('%d replicates, %.0f s' % (r + 1, time.time() - t0), flush=True)
                json.dump({'K': 40, 'B': r + 1, 'seed': SEED, 'full': full, 'reps': reps}, open(OUT, 'w'))
    json.dump({'K': 40, 'B': B, 'seed': SEED, 'full': full, 'reps': reps}, open(OUT, 'w'))
    print('done in %.0f s' % (time.time() - t0), flush=True)
