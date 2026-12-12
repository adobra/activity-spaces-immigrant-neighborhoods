"""activity_spaces.py - level-gamma activity spaces of the SafeGraph devices on a 250 m grid, their size by the type of
the home tract, and contextual exposure to the foreign-born over them (methods of the HIV exposure paper, Wu et al.).

Run:  python3 activity_spaces.py OUTDIR TAU_MINUTES NODAL_CSV PUBDIR [MIN_HOURS]
  OUTDIR     output folder of cpt_from_pings.py (cpt_shards/, kc_devices.csv, kc_tract_raster.json)
  NODAL_CSV  tract covariates with tract10, group (enclave/mixed/native), fb_share, pop, density
  PUBDIR     folder for aggregate results (no device-level data)
Device-level results stay in OUTDIR (activity_spaces_cpt<tau>.csv.gz).

Activity distribution of a device: its gap-free seconds in each 250 m grid cell (CPT estimator, threshold tau),
divided by its total. The level-gamma activity space AS_gamma is the smallest set of cells holding at least gamma% of
the time (cells in decreasing order of time). Contextual exposure over AS_gamma is the time-weighted mean, over the
cells in AS_gamma, of the foreign-born share of the tract the time was spent in (a cell crossed by a tract boundary
contributes each piece with its own tract). The home activity space is AS_50. E_home = exposure over AS_50,
E_overall = exposure over all cells (AS_100), E_away = exposure over the cells outside AS_50.

Activity space size model (as Eq. 16 of the HIV paper, with independence working correlation): Poisson log-linear
model for |AS_gamma|, gamma = 50, 55, ..., 95, with the type of the home tract, a natural cubic spline in gamma
(knots 65 and 80) and its interactions with the type, the log of the device's gap-free hours and the log population
density of its home tract; standard errors are cluster-robust (sandwich) by device.
"""
import sys, os, glob, json, math
import numpy as np
import pandas as pd

GAMMAS = np.arange(50, 101)                       # activity space levels, percent
MODEL_GAMMAS = np.arange(50, 96, 5)
TAU_GRID = [10, 15, 20, 30, 45, 60, 90, 120]


def ns_basis(g, xi=(50.0, 65.0, 80.0, 95.0)):
    """Natural cubic spline basis in gamma with boundary knots 50 and 95 and interior knots 65 and 80 (three columns,
    truncated power form of Hastie, Tibshirani and Friedman, Eq. 5.4), on gamma rescaled to [0, 1]."""
    x = (np.asarray(g, float) - xi[0]) / (xi[-1] - xi[0])
    k = [(v - xi[0]) / (xi[-1] - xi[0]) for v in xi]
    def d(i):
        return (np.maximum(x - k[i], 0) ** 3 - np.maximum(x - k[-1], 0) ** 3) / (k[-1] - k[i])
    return np.column_stack([x] + [d(i) - d(len(k) - 2) for i in range(len(k) - 2)])


def poisson_cluster(y, X, groups, iters=50):
    """Poisson GLM by IRLS with cluster-robust (sandwich) covariance."""
    beta = np.zeros(X.shape[1]); beta[0] = np.log(y.mean())
    for _ in range(iters):
        eta = X @ beta; mu = np.exp(eta)
        z = eta + (y - mu) / mu
        W = mu
        XtW = X.T * W
        new = np.linalg.solve(XtW @ X, XtW @ z)
        if np.max(np.abs(new - beta)) < 1e-9:
            beta = new; break
        beta = new
    mu = np.exp(X @ beta)
    bread = np.linalg.inv((X.T * mu) @ X)
    score = X * (y - mu)[:, None]
    g = pd.factorize(groups)[0]
    S = np.zeros((g.max() + 1, X.shape[1]))
    np.add.at(S, g, score)
    G = g.max() + 1; n, p = X.shape
    meat = S.T @ S * (G / (G - 1))
    V = bread @ meat @ bread
    return beta, V


def norm_p(z):
    return math.erfc(abs(z) / math.sqrt(2))


def main(out, tau, nodal_csv, pub, min_hours=1.0):
    q = TAU_GRID.index(tau)
    nod = pd.read_csv(nodal_csv, dtype={'tract10': str}).set_index('tract10')
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
    geo = meta['geoids']
    fb = np.full(len(geo), np.nan)
    for i, g in enumerate(geo):
        if g in nod.index:
            fb[i] = nod.loc[g, 'fb_share']
    d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
    d = d[d.home_tract.isin(set(geo))]
    home = pd.Series(pd.Categorical(d.home_tract, categories=geo).codes.astype(np.int64),
                     index=d.UniqueIDs.astype(np.int64).values)
    rows = []
    for p in sorted(glob.glob(os.path.join(out, 'cpt_shards', '*.npz'))):
        z = np.load(p)
        dev, cell, trc = z['g_dev'], z['g_cell'].astype(np.int64), z['g_tract'].astype(np.int64)
        sec = z['g_sec'][:, q].astype(np.float64)
        m = (sec > 0) & np.isfinite(fb[trc])
        dev, cell, trc, sec = dev[m], cell[m], trc[m], sec[m]
        f = fb[trc]
        # cell totals per device, cells in decreasing order of time
        key = dev * 200_000 + cell
        uk, inv = np.unique(key, return_inverse=True)
        csec = np.bincount(inv, weights=sec)
        cfb = np.bincount(inv, weights=sec * f) / csec                    # time-weighted FB share within the cell
        cdev = uk // 200_000
        o = np.lexsort((-csec, cdev)); cdev, csec, cfb = cdev[o], csec[o], cfb[o]
        ud, start, cnt = np.unique(cdev, return_index=True, return_counts=True)
        for dv, s0, n in zip(ud, start, cnt):
            t = csec[s0:s0 + n]; e = cfb[s0:s0 + n]
            tot = t.sum()
            if tot / 3600 < min_hours:
                continue
            cum = np.cumsum(t) / tot
            # smallest number of cells reaching each level (ties in time do not change the count)
            size = np.searchsorted(cum, GAMMAS / 100 - 1e-12) + 1
            size = np.minimum(size, n)
            cw = np.cumsum(t * e)
            expo = cw[size - 1] / np.cumsum(t)[size - 1]
            k50 = size[0]
            away = (cw[-1] - cw[k50 - 1]) / (tot - np.cumsum(t)[k50 - 1]) if n > k50 else np.nan
            rows.append(dict(dev=int(dv), hours=tot / 3600, cells=int(n), e_away=away,
                             **{'s%d' % g: int(s) for g, s in zip(GAMMAS, size)},
                             **{'e%d' % g: float(x) for g, x in zip(GAMMAS, expo)}))
    A = pd.DataFrame(rows)
    A['home'] = home.reindex(A.dev.values).values
    A['home_tract'] = [geo[i] for i in A.home]
    A['type'] = nod.reindex(A.home_tract)['group'].values
    A['dens'] = nod.reindex(A.home_tract)['density'].values
    A['fb_home'] = fb[A.home.values]
    A = A[A.type.notna()]
    A.to_csv(os.path.join(out, 'activity_spaces_cpt%d.csv.gz' % tau), index=False)
    os.makedirs(pub, exist_ok=True)
    types = ['enclave', 'mixed', 'native']
    print('devices with at least %.1f gap-free hours in King County cells: %d (enclave %d, mixed %d, native %d)' % (
        min_hours, len(A), *(int((A.type == t).sum()) for t in types)))

    # sizes and exposure curves by type (aggregates only)
    cur = []
    for t in types:
        B = A[A.type == t]
        for g in GAMMAS:
            s = B['s%d' % g]; e = B['e%d' % g] * 100
            cur.append(dict(type=t, gamma=int(g), n=len(B), size_mean=s.mean(), size_q1=s.quantile(.25),
                            size_median=s.median(), size_q3=s.quantile(.75), expo_mean=e.mean(),
                            expo_se=e.std(ddof=1) / np.sqrt(len(B)), expo_q1=e.quantile(.25), expo_median=e.median(),
                            expo_q3=e.quantile(.75)))
    C = pd.DataFrame(cur); C.to_csv(os.path.join(pub, 'activity_space_curves_cpt%d.csv' % tau), index=False)

    # home versus overall and away exposure, paired, by type
    pr = []
    for t in types + ['all']:
        B = A if t == 'all' else A[A.type == t]
        for a, b in (('e50', 'e100'), ('e50', 'e_away')):
            dd = ((B[a] - B[b]) * 100).dropna()
            m, se = dd.mean(), dd.std(ddof=1) / np.sqrt(len(dd))
            pr.append(dict(type=t, contrast='%s-%s' % (a, b), n=len(dd), mean_home=(B.loc[dd.index, a] * 100).mean(),
                           mean_other=(B.loc[dd.index, b] * 100).mean(), diff=m, lo=m - 1.96 * se, hi=m + 1.96 * se,
                           z=m / se, p=norm_p(m / se), share_lower=float((dd < 0).mean())))
    P = pd.DataFrame(pr); P.to_csv(os.path.join(pub, 'home_vs_overall_cpt%d.csv' % tau), index=False)

    # agreement of the home activity space with the SafeGraph home tract
    agree = []
    for p in sorted(glob.glob(os.path.join(out, 'cpt_shards', '*.npz'))):
        z = np.load(p)
        dev, trc, sec = z['g_dev'], z['g_tract'].astype(np.int64), z['g_sec'][:, q].astype(np.float64)
        m = sec > 0
        T = pd.DataFrame({'dev': dev[m], 'tract': trc[m], 'sec': sec[m]}).groupby(['dev', 'tract']).sec.sum().reset_index()
        T = T[T.dev.isin(set(A.dev))]
        T['tot'] = T.groupby('dev').sec.transform('sum')
        T = T.sort_values(['dev', 'sec'], ascending=[True, False])
        T['cum'] = T.groupby('dev').sec.cumsum() / T.tot
        T['in50'] = (T.cum - T.sec / T.tot) < 0.5
        T['home'] = home.reindex(T.dev.values).values
        top = T.groupby('dev').head(1)
        h50 = T[T.in50].groupby('dev').apply(lambda x: bool((x.tract == x.home).any()), include_groups=False)
        hs = T[T.tract == T.home].groupby('dev').sec.sum() / T.groupby('dev').tot.first()
        agree.append(pd.DataFrame({'dev': top.dev.values, 'top_is_home': (top.tract == top.home).values}).merge(
            h50.rename('home_in_as50').reset_index(), on='dev').merge(hs.rename('home_share').reset_index(), on='dev', how='left'))
    G = pd.concat(agree).fillna({'home_share': 0})
    G = G.merge(A[['dev', 'type']], on='dev')
    ag = G.groupby('type')[['top_is_home', 'home_in_as50', 'home_share']].mean()
    ag.loc['all'] = G[['top_is_home', 'home_in_as50', 'home_share']].mean()
    ag.to_csv(os.path.join(pub, 'home_agreement_cpt%d.csv' % tau))

    # activity space size model
    M = A[['dev', 'type', 'hours', 'dens'] + ['s%d' % g for g in MODEL_GAMMAS]].melt(
        id_vars=['dev', 'type', 'hours', 'dens'], var_name='lev', value_name='size')
    M['gamma'] = M.lev.str[1:].astype(float)
    Bs = ns_basis(M.gamma.values)
    enc = (M.type == 'enclave').values.astype(float); mix = (M.type == 'mixed').values.astype(float)
    lh = np.log(M.hours.values); lh = (lh - lh.mean()) / lh.std()
    ld = np.log(M.dens.values); ld = (ld - ld.mean()) / ld.std()
    X = np.column_stack([np.ones(len(M)), enc, mix, Bs, enc[:, None] * Bs, mix[:, None] * Bs, lh, ld])
    names = ['const', 'enclave', 'mixed'] + ['B%d' % i for i in range(Bs.shape[1])] + \
            ['enclave:B%d' % i for i in range(Bs.shape[1])] + ['mixed:B%d' % i for i in range(Bs.shape[1])] + ['log_hours', 'log_density']
    beta, V = poisson_cluster(M['size'].values.astype(float), X, M.dev.values)
    rr = []
    for g in MODEL_GAMMAS:
        b = ns_basis(np.array([float(g)]))[0]
        for t, col in (('enclave', 1), ('mixed', 2)):
            idx = [col] + [3 + Bs.shape[1] * (1 if t == 'enclave' else 2) + i for i in range(Bs.shape[1])]
            c = np.zeros(len(beta)); c[idx[0]] = 1; c[idx[1:]] = b
            est = c @ beta; se = math.sqrt(c @ V @ c)
            rr.append(dict(gamma=int(g), type=t, rr=math.exp(est), lo=math.exp(est - 1.96 * se),
                           hi=math.exp(est + 1.96 * se), p=norm_p(est / se)))
    R = pd.DataFrame(rr); R.to_csv(os.path.join(pub, 'activity_space_size_rr_cpt%d.csv' % tau), index=False)
    coef = pd.DataFrame({'term': names, 'estimate': beta, 'se': np.sqrt(np.diag(V))})
    coef.to_csv(os.path.join(pub, 'activity_space_size_model_cpt%d.csv' % tau), index=False)
    # joint Wald tests
    def wald(idx):
        b = beta[idx]; W = V[np.ix_(idx, idx)]
        return float(b @ np.linalg.solve(W, b)), len(idx)
    k = Bs.shape[1]
    tests = {'type (all terms)': wald([1, 2] + list(range(3 + k, 3 + 3 * k))),
             'type x gamma': wald(list(range(3 + k, 3 + 3 * k))),
             'log hours': wald([3 + 3 * k]), 'log density': wald([4 + 3 * k])}
    pd.DataFrame([(a, w, df) for a, (w, df) in tests.items()], columns=['terms', 'chi2', 'df']).to_csv(
        os.path.join(pub, 'activity_space_size_wald_cpt%d.csv' % tau), index=False)
    with pd.option_context('display.width', 150):
        print(C[C.gamma.isin([50, 75, 90, 95, 100])][['type', 'gamma', 'size_mean', 'size_median', 'expo_mean']].round(2).to_string(index=False))
        print(P.round(3).to_string(index=False)); print(ag.round(3)); print(R.round(3).to_string(index=False))
        print(pd.DataFrame([(a, round(w, 1), df) for a, (w, df) in tests.items()], columns=['terms', 'chi2', 'df']).to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], float(sys.argv[5]) if len(sys.argv) > 5 else 1.0)
