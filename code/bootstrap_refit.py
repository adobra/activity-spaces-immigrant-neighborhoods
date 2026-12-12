"""bootstrap_refit.py - bootstrap intervals for the exposure measures with the gravity benchmark refitted in every
replicate (aggregates only).

Run:  python3 bootstrap_refit.py OUTDIR PROJECT_DIR PUBDIR [B] [THETA_CSV]
  OUTDIR       output folder of cpt_from_pings.py (cpt_shards/, kc_devices.csv, kc_tract_raster.json), outside Dropbox
  PROJECT_DIR  the project folder (Analysis/ame/inputs, Analysis/exposure)
  PUBDIR       folder for the aggregate results (bootstrap_refit_cpt60.csv)
  B            bootstrap replicates (default 1000)
  THETA_CSV    optional: theta_397.csv, to check that the point estimate reproduces the relational strengths
  START COUNT  optional: run replicates START to START + COUNT - 1 only and cache them in ~/boot8_cache (the draws
               are the same as in one run); START = merge combines the cached replicates into the output file

Progress is saved every 100 replicates to bootstrap_refit_partial.csv in the home folder (outside the project).
Every device with at least one hour of assigned time gets a Poisson(1) weight, independently (the same seed and draws
as bootstrap_exposure.py), and the relational strengths of each home tract are recomputed as the weighted average of
its residents' individual proportional times (60-minute gap threshold). In every replicate the gravity benchmark (a
Poisson model of the shares of time away from home with origin fixed effects, a natural spline in log distance, and
the log population and log(1 + jobs) of the destination) is refitted, and so is the same model without jobs. The
inward benchmark keeps each origin's time away from home in the replicate, p_k (1 - theta_kk), and spreads it over
destinations by the benchmark. The census shares, the home assignment and the tract types are held fixed, so the
intervals describe the sampling of devices only. Percentile intervals (2.5% and 97.5%).
"""
import sys, os, glob, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from robustness_tract import ns_basis

TAU_TRACT = [5, 10, 15, 20, 30, 45, 60, 90, 120, 180, 240, 360, 0]


def load(out, tau):
    q = TAU_TRACT.index(tau)
    geo = json.load(open(os.path.join(out, 'kc_tract_raster.json')))['geoids']
    d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
    d = d[d.home_tract.isin(set(geo))]
    home = pd.Series(pd.Categorical(d.home_tract, categories=geo).codes.astype(np.int64), index=d.UniqueIDs.astype(np.int64).values)
    D, K, S = [], [], []
    for p in sorted(glob.glob(os.path.join(out, 'cpt_shards', '*.npz'))):
        z = np.load(p)
        sec = z['t_sec'][:, q].astype(np.float64); m = sec > 0
        D.append(z['t_dev'][m]); K.append(z['t_tract'][m].astype(np.int64)); S.append(sec[m])
    D, K, S = np.concatenate(D), np.concatenate(K), np.concatenate(S)
    ud, inv = np.unique(D, return_inverse=True)
    tot = np.bincount(inv, weights=S)
    return geo, ud, inv, K, S, tot, home.reindex(ud).values


def ppml_origin(y, X, o, n, b0, maxit=60, tol=1e-9):
    """Poisson pseudo-maximum likelihood with origin fixed effects, concentrated out (Newton with step halving)."""
    b = np.array(b0, float)
    Sy = np.bincount(o, weights=y, minlength=n); keep = Sy > 0
    def prof(b):
        e = np.exp(X @ b); Se = np.bincount(o, weights=e, minlength=n)
        return (Sy[keep] * np.log(Sy[keep] / Se[keep])).sum() + y @ (X @ b), e, Se
    ll, e, Se = prof(b)
    for it in range(maxit):
        mu = e * np.where(keep, Sy / np.maximum(Se, 1e-300), 0)[o]
        g = X.T @ (y - mu)
        Xm = X * mu[:, None]
        Ag = np.column_stack([np.bincount(o, weights=Xm[:, j], minlength=n) for j in range(X.shape[1])])
        H = X.T @ Xm - (Ag[keep] / Sy[keep][:, None]).T @ Ag[keep]
        step = np.linalg.solve(H, g)
        t = 1.0
        while True:
            ll_new, e_new, Se_new = prof(b + t * step)
            if ll_new >= ll - 1e-12 or t < 1e-4:
                break
            t /= 2
        b = b + t * step; ll, e, Se = ll_new, e_new, Se_new
        if np.abs(t * step).max() < tol:
            break
    mu = e * np.where(keep, Sy / np.maximum(Se, 1e-300), 0)[o]
    return b, mu, it + 1


class Setup:
    def __init__(self, proj, geo):
        nod = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'), dtype={'tract10': str})
        ex = pd.read_csv(os.path.join(proj, 'Analysis', 'exposure', 'tract_exposure_measures.csv'),
                         dtype={'tract10': str}).set_index('tract10')
        dy = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'dyadic_covariates.csv.gz'),
                         dtype={'home_tract10': str, 'dest_tract10': str})
        self.ids = list(nod.tract10); n = len(self.ids); self.n = n
        self.pos = np.array([geo.index(g) for g in self.ids])
        ex = ex.loc[self.ids]
        self.pi = ex.pi.values; self.pop = ex['pop'].values.astype(float); self.fb = ex.fb.values.astype(float)
        self.nb = self.pop - self.fb
        self.g = nod.group.values
        self.G = {t: self.g == t for t in ('enclave', 'mixed', 'native')}
        self.off = ~np.eye(n, dtype=bool)
        p = {g: i for i, g in enumerate(self.ids)}
        Dm = np.full((n, n), np.nan)
        oi = dy.home_tract10.map(p); di = dy.dest_tract10.map(p); ok = oi.notna() & di.notna()
        Dm[oi[ok].astype(int), di[ok].astype(int)] = dy.dist_km[ok]
        self.o, self.d = np.nonzero(self.off)
        ld = np.log(Dm[self.o, self.d]); self.Bd, _ = ns_basis(ld, 4)
        z = lambda v: (v - v.mean()) / v.std(ddof=1)
        jobs = nod.jobs_kc_residents.values.astype(float)
        self.X = {'gravity': np.column_stack([self.Bd, z(np.log(self.pop)[self.d]), z(np.log1p(jobs)[self.d])]),
                  'nojobs': np.column_stack([self.Bd, z(np.log(self.pop)[self.d])])}
        self.b0 = {k: np.zeros(v.shape[1]) for k, v in self.X.items()}
        self.Wfix = {}
        for a in (1.5, 2.0):
            W = np.zeros((n, n)); W[self.o, self.d] = self.pop[self.d] * np.maximum(Dm[self.o, self.d], 0.1) ** (-a)
            self.Wfix['invdist%.1f' % a] = W / W.sum(1, keepdims=True)
        self.res_gap = self.county(self.pi)[2]

    def county(self, E):
        I = (self.fb * E).sum() / self.fb.sum(); X = (self.nb * E).sum() / self.nb.sum()
        return I, X, I - X

    def measures(self, theta_full, warm=True):
        n, pi, off, G = self.n, self.pi, self.off, self.G
        th = theta_full[np.ix_(self.pos, self.pos)]
        th = th / th.sum(1, keepdims=True)
        act = th @ pi
        A = th * off; A = A / A.sum(1, keepdims=True)
        away = A @ pi
        home = np.diag(th).copy()
        W = self.pop[:, None] * th * off
        comp_in = (W * pi[:, None]).sum(0) / W.sum(0)
        r = {}
        for lab, E in (('act', act), ('away', away)):
            for t in G:
                r['%s_%s' % (lab, t)] = E[G[t]].mean()
            r['%s_EN' % lab] = r['%s_enclave' % lab] - r['%s_native' % lab]
            I, X, gap = self.county(E)
            r['%s_I' % lab], r['%s_X' % lab], r['%s_gap' % lab] = I, X, gap
            r['%s_rel' % lab] = gap / self.res_gap
        for t in G:
            r['home_%s' % t] = home[G[t]].mean(); r['out_%s' % t] = 1 - r['home_%s' % t]
            r['in_%s' % t] = comp_in[G[t]].mean()
            for u in G:
                r['trip_%s_%s' % (t, u)] = A[np.ix_(G[t], G[u])].sum(1).mean()
        r['out_EN'] = r['out_enclave'] - r['out_native']
        wout = self.pop * (1 - home)
        y = A[self.o, self.d]
        Wb = dict(self.Wfix)
        for k, X in self.X.items():
            b, mu, its = ppml_origin(y, X, self.o, n, self.b0[k])
            if not warm:
                self.b0[k] = b
            r['iterations_%s' % k] = its
            Wk = np.zeros((n, n)); Wk[self.o, self.d] = mu; Wb[k] = Wk / Wk.sum(1, keepdims=True)
        for k, Wk in Wb.items():
            bo = Wk @ pi
            Win = Wk * wout[:, None]; bi = (Win * pi[:, None]).sum(0) / Win.sum(0)
            I, X, gap = self.county(bo)
            r['%s_gap' % k] = gap; r['%s_obs_over_bench' % k] = r['away_gap'] / gap - 1
            for t in G:
                r['%s_dep_out_%s' % (k, t)] = (away - bo)[G[t]].mean()
                r['%s_dep_in_%s' % (k, t)] = (comp_in - bi)[G[t]].mean()
                r['%s_bench_%s' % (k, t)] = bo[G[t]].mean()
                for u in G:
                    r['%s_trip_%s_%s' % (k, t, u)] = Wk[np.ix_(G[t], G[u])].sum(1).mean()
            r['%s_native_enclave_ratio' % k] = r['trip_native_enclave'] / r['%s_trip_native_enclave' % k] - 1
            r['%s_native_native_ratio' % k] = r['trip_native_native'] / r['%s_trip_native_native' % k] - 1
            r['%s_corr_out_in' % k] = np.corrcoef(away - bo, comp_in - bi)[0, 1]
        return r


def main(out, proj, pub, B=1000, theta_csv=None, start=None, count=None):
    os.makedirs(pub, exist_ok=True)
    cache = os.path.join(os.path.expanduser('~'), 'boot8_cache'); os.makedirs(cache, exist_ok=True)
    if start == 'merge':
        point = pd.read_csv(os.path.join(cache, 'point.csv'), index_col=0).iloc[:, 0]
        Rp = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(cache, 'reps_*.csv')))], ignore_index=True)
        assert len(Rp) == B, (len(Rp), B)
        ci = pd.DataFrame({'estimate': point, 'lo': Rp.quantile(0.025), 'hi': Rp.quantile(0.975), 'se': Rp.std()})
        ci['replicates'] = B
        ci.to_csv(os.path.join(pub, 'bootstrap_refit_cpt60.csv'))
        with pd.option_context('display.width', 160, 'display.max_rows', 400):
            print((ci * 100).round(2).to_string())
        return
    geo, ud, inv, K, S, tot, homes = load(out, 60)
    homes = np.asarray(homes, dtype=np.int64)
    ng = len(geo)
    ok = (tot / 3600 >= 1.0) & (homes >= 0)
    sel = ok[inv]
    row = homes[inv][sel]; col = K[sel]; mu = (S / tot[inv])[sel]; dsel = inv[sel]
    flat = row * ng + col

    def theta(w):
        num = np.bincount(flat, weights=w[dsel] * mu, minlength=ng * ng).reshape(ng, ng)
        den = np.bincount(homes[ok], weights=w[ok], minlength=ng)
        return num / np.maximum(den, 1e-12)[:, None]

    M = Setup(proj, geo)
    one = np.ones(ud.size)
    th0 = theta(one)
    point = M.measures(th0, warm=False)            # sets the warm starts at the point estimates
    if theta_csv:
        T = pd.read_csv(theta_csv, dtype={'home_tract10': str}).set_index('home_tract10')
        T.columns = T.columns.astype(str)
        T = T.loc[M.ids, M.ids].values; T = T / T.sum(1, keepdims=True)
        th = th0[np.ix_(M.pos, M.pos)]; th = th / th.sum(1, keepdims=True)
        point['check_theta_max_abs_diff'] = float(np.abs(th - T).max())
    pd.Series(point).to_csv(os.path.join(cache, 'point.csv'))
    rng = np.random.default_rng(2026)
    first = int(start) if start is not None else 0
    last = min(B, first + int(count)) if count is not None else B
    for b in range(first):                 # the same draws as bootstrap_exposure.py: skip the earlier replicates
        rng.poisson(1.0, ud.size)
    reps = []
    for b in range(first, last):
        w = rng.poisson(1.0, ud.size).astype(float)
        reps.append(M.measures(theta(w)))
    if start is not None:
        pd.DataFrame(reps).to_csv(os.path.join(cache, 'reps_%04d.csv' % first), index=False)
        print('replicates %d to %d saved' % (first, last - 1)); return
    for b in range(0):
        if (b + 1) % 100 == 0:
            print('replicate', b + 1, flush=True)
            pd.DataFrame(reps).to_csv(os.path.join(os.path.expanduser('~'), 'bootstrap_refit_partial.csv'), index=False)
    Rp = pd.DataFrame(reps)
    ci = pd.DataFrame({'estimate': pd.Series(point), 'lo': Rp.quantile(0.025), 'hi': Rp.quantile(0.975), 'se': Rp.std()})
    ci['replicates'] = B
    ci.to_csv(os.path.join(pub, 'bootstrap_refit_cpt60.csv'))
    with pd.option_context('display.width', 160, 'display.max_rows', 400):
        print((ci * 100).round(2).to_string())


if __name__ == '__main__':
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]) if len(a) > 3 else 1000, (a[4] or None) if len(a) > 4 else None,
         a[5] if len(a) > 5 else None, a[6] if len(a) > 6 else None)
