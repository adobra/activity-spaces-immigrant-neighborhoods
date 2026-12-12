"""activity_space_tract_clustered.py - the activity-space summaries of the figure and table of individual activity
spaces, with standard errors clustered by home tract (aggregates only).

The type of a device's home tract is a characteristic of tracts, and the devices of a tract share it, so the standard
errors of the comparisons between types of home tract are clustered by home tract rather than by device.

Run:  python3 activity_space_tract_clustered.py DEVICE_CSV_GZ PUBDIR
  DEVICE_CSV_GZ  activity_spaces_cpt60.csv.gz from activity_spaces.py (kept outside Dropbox)
  PUBDIR         folder for the aggregate tables (Analysis/activity_spaces)

Writes
  activity_space_size_rr_tract_cpt60.csv     rate ratios of the size model (levels 50, 55, ..., 95), as in
                                             activity_spaces.py, with standard errors clustered by home tract
  activity_space_size_wald_tract_cpt60.csv   robust Wald tests with the same clustering, and the factor per standard
                                             deviation of log hours and of log density
  exposure_change_by_level_tract_cpt60.csv   mean change in exposure from the core (level 50) to each level, by type of
                                             home tract, with standard errors clustered by home tract
  home_overall_tract_cpt60.csv               paired differences (core minus full, core minus outside the core) and
                                             enclave-native and mixed-native differences, clustered by home tract
"""
import sys, os, math
import numpy as np
import pandas as pd

MODEL_GAMMAS = np.arange(50, 96, 5)


def ns_basis(g, xi=(50.0, 65.0, 80.0, 95.0)):
    x = (np.asarray(g, float) - xi[0]) / (xi[-1] - xi[0])
    k = [(v - xi[0]) / (xi[-1] - xi[0]) for v in xi]
    def d(i):
        return (np.maximum(x - k[i], 0) ** 3 - np.maximum(x - k[-1], 0) ** 3) / (k[-1] - k[i])
    return np.column_stack([x] + [d(i) - d(len(k) - 2) for i in range(len(k) - 2)])


def poisson_cluster(y, X, groups, iters=60):
    beta = np.zeros(X.shape[1]); beta[0] = np.log(y.mean())
    for _ in range(iters):
        eta = X @ beta; mu = np.exp(eta); z = eta + (y - mu) / mu
        XtW = X.T * mu
        new = np.linalg.solve(XtW @ X, XtW @ z)
        if np.max(np.abs(new - beta)) < 1e-10:
            beta = new; break
        beta = new
    mu = np.exp(X @ beta)
    bread = np.linalg.inv((X.T * mu) @ X)
    g = pd.factorize(groups)[0]; S = np.zeros((g.max() + 1, X.shape[1])); np.add.at(S, g, X * (y - mu)[:, None])
    G = g.max() + 1
    V = bread @ (S.T @ S * (G / (G - 1))) @ bread
    return beta, V


def cluster_mean(v, cl):
    """Mean and cluster-robust standard error of a mean."""
    v = np.asarray(v, float); m = v.mean()
    g = pd.factorize(np.asarray(cl))[0]; s = np.bincount(g, weights=v - m)
    G = g.max() + 1
    return m, math.sqrt((s ** 2).sum() * G / (G - 1)) / v.size


def cluster_diff(x, cx, y, cy):
    """Difference of two means from disjoint sets of clusters, with cluster-robust standard errors."""
    mx, sx = cluster_mean(x, cx); my, sy = cluster_mean(y, cy)
    return mx - my, math.sqrt(sx ** 2 + sy ** 2)


def chi2_sf(x, df):
    """Upper tail of the chi-squared distribution (series for the regularized gamma function)."""
    a, z = df / 2.0, x / 2.0
    if z <= 0:
        return 1.0
    if z < a + 1:
        term = s = 1.0 / a; n = a
        while abs(term) > 1e-15 * abs(s):
            n += 1; term *= z / n; s += term
        return max(0.0, 1.0 - s * math.exp(-z + a * math.log(z) - math.lgamma(a)))
    b = z + 1 - a; c = 1e300; d = 1 / b; h = d                     # continued fraction (Lentz)
    for i in range(1, 500):
        an = -i * (i - a); b += 2
        d = an * d + b; d = 1 / d if abs(d) > 1e-300 else 1e300
        c = b + an / c if abs(c) > 1e-300 else b
        h *= d * c
        if abs(d * c - 1) < 1e-15:
            break
    return math.exp(-z + a * math.log(z) - math.lgamma(a)) * h


def main(src, pub):
    A = pd.read_csv(src)
    # ---- size model, as in activity_spaces.py, clustered by home tract -------------------------------------------
    M = A[['dev', 'type', 'hours', 'dens', 'home_tract'] + ['s%d' % g for g in MODEL_GAMMAS]].melt(
        id_vars=['dev', 'type', 'hours', 'dens', 'home_tract'], var_name='lev', value_name='size')
    M['gamma'] = M.lev.str[1:].astype(float)
    Bs = ns_basis(M.gamma.values); k = Bs.shape[1]
    enc = (M.type == 'enclave').values.astype(float); mix = (M.type == 'mixed').values.astype(float)
    lh = np.log(M.hours.values); lh = (lh - lh.mean()) / lh.std()
    ld = np.log(M.dens.values); ld = (ld - ld.mean()) / ld.std()
    X = np.column_stack([np.ones(len(M)), enc, mix, Bs, enc[:, None] * Bs, mix[:, None] * Bs, lh, ld])
    beta, V = poisson_cluster(M['size'].values.astype(float), X, M.home_tract.values)
    rr = []
    for g in MODEL_GAMMAS:
        b = ns_basis(np.array([float(g)]))[0]
        for t, col in (('enclave', 1), ('mixed', 2)):
            idx = [col] + [3 + k * (1 if t == 'enclave' else 2) + i for i in range(k)]
            c = np.zeros(len(beta)); c[idx[0]] = 1; c[idx[1:]] = b
            est = c @ beta; se = math.sqrt(c @ V @ c)
            rr.append(dict(gamma=int(g), type=t, rr=math.exp(est), lo=math.exp(est - 1.96 * se),
                           hi=math.exp(est + 1.96 * se)))
    pd.DataFrame(rr).to_csv(os.path.join(pub, 'activity_space_size_rr_tract_cpt60.csv'), index=False)

    def wald(idx):
        b = beta[idx]; W = V[np.ix_(idx, idx)]
        w = float(b @ np.linalg.solve(W, b))
        return w, len(idx), chi2_sf(w, len(idx))
    tests = {'type (all terms)': wald([1, 2] + list(range(3 + k, 3 + 3 * k))),
             'type x gamma': wald(list(range(3 + k, 3 + 3 * k))),
             'log hours': wald([3 + 3 * k]), 'log density': wald([4 + 3 * k])}
    W = pd.DataFrame([(a, w, df, p) for a, (w, df, p) in tests.items()], columns=['terms', 'chi2', 'df', 'p'])
    W['factor_per_sd'] = [np.nan, np.nan, math.exp(beta[3 + 3 * k]), math.exp(beta[4 + 3 * k])]
    W.to_csv(os.path.join(pub, 'activity_space_size_wald_tract_cpt60.csv'), index=False)

    # ---- change in exposure from the core activity space, clustered by home tract ----------------------------------
    rows = []
    for t in ('enclave', 'mixed', 'native', 'all'):
        B = A if t == 'all' else A[A.type == t]
        for g in range(50, 101):
            m, se = cluster_mean((B['e%d' % g] - B['e50']).values * 100, B.home_tract.values)
            rows.append(dict(type=t, gamma=g, n=len(B), diff_mean=m, diff_se=se))
    pd.DataFrame(rows).to_csv(os.path.join(pub, 'exposure_change_by_level_tract_cpt60.csv'), index=False)

    # ---- paired and type differences, clustered by home tract ------------------------------------------------------
    out = []
    for t in ('enclave', 'mixed', 'native', 'all'):
        B = A if t == 'all' else A[A.type == t]
        for k2, col in (('core_minus_full', 'e100'), ('core_minus_outside', 'e_away')):
            d = B[['home_tract', 'e50', col]].dropna()
            m, se = cluster_mean((d.e50 - d[col]).values * 100, d.home_tract.values)
            out.append(dict(kind='paired', type=t, measure=k2, estimate=m, lo=m - 1.96 * se, hi=m + 1.96 * se, n=len(d)))
    for col, name in (('fb_home', 'residence'), ('e50', 'core'), ('e100', 'full'), ('e_away', 'outside')):
        for a in ('enclave', 'mixed'):
            x = A.loc[A.type == a, ['home_tract', col]].dropna(); y = A.loc[A.type == 'native', ['home_tract', col]].dropna()
            dd, se = cluster_diff(x[col].values * 100, x.home_tract.values, y[col].values * 100, y.home_tract.values)
            out.append(dict(kind='type difference', type='%s-native' % a, measure=name, estimate=dd, lo=dd - 1.96 * se,
                            hi=dd + 1.96 * se, n=len(x) + len(y)))
    O = pd.DataFrame(out)
    O.to_csv(os.path.join(pub, 'home_overall_tract_cpt60.csv'), index=False)
    with pd.option_context('display.width', 200, 'display.max_rows', 200):
        print(pd.DataFrame(rr).round(3).to_string(index=False))
        print(W.round(4).to_string(index=False))
        print(O.round(3).to_string(index=False))
        ch = pd.DataFrame(rows)
        print(ch[ch.gamma.isin([75, 95, 100])].round(3).to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
