"""activity_space_robustness.py - checks of the individual activity-space results (aggregates only).

Run:  python3 activity_space_robustness.py DEVICE_CSV_GZ PUBDIR
  DEVICE_CSV_GZ  activity_spaces_cpt60.csv.gz from activity_spaces.py (kept outside Dropbox)

Size model (log-linear, levels 50, 55, ..., 95), as in activity_spaces.py, with standard errors clustered by home tract
instead of device, and two variants: without the hours of assigned time, and with a separate log-hours slope at each
level (log hours interacted with the spline in the level). Paired differences in exposure (core minus full activity
space, core minus outside the core) and the enclave-native differences, with standard errors clustered by home tract.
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
    g = pd.factorize(cl)[0]; s = np.bincount(g, weights=v - m)
    G = g.max() + 1
    return m, math.sqrt((s ** 2).sum() * G / (G - 1)) / v.size


def main(src, pub):
    A = pd.read_csv(src)
    rows = []
    M = A[['dev', 'type', 'hours', 'dens', 'home_tract'] + ['s%d' % g for g in MODEL_GAMMAS]].melt(
        id_vars=['dev', 'type', 'hours', 'dens', 'home_tract'], var_name='lev', value_name='size')
    M['gamma'] = M.lev.str[1:].astype(float)
    Bs = ns_basis(M.gamma.values); k = Bs.shape[1]
    enc = (M.type == 'enclave').values.astype(float); mix = (M.type == 'mixed').values.astype(float)
    lh = np.log(M.hours.values); lh = (lh - lh.mean()) / lh.std()
    ldn = np.log(M.dens.values); ldn = (ldn - ldn.mean()) / ldn.std()
    base = [np.ones(len(M)), enc, mix, Bs, enc[:, None] * Bs, mix[:, None] * Bs]
    specs = {'main, clustered by device': (base + [lh, ldn], M.dev.values),
             'main, clustered by home tract': (base + [lh, ldn], M.home_tract.values),
             'without hours, clustered by home tract': (base + [ldn], M.home_tract.values),
             'hours slope by level, clustered by home tract': (base + [lh, lh[:, None] * Bs, ldn], M.home_tract.values)}
    for name, (cols, cl) in specs.items():
        X = np.column_stack(cols)
        beta, V = poisson_cluster(M['size'].values.astype(float), X, cl)
        for g in (50, 75, 95):
            b = ns_basis(np.array([float(g)]))[0]
            for t, col, off in (('enclave', 1, 3 + k), ('mixed', 2, 3 + 2 * k)):
                c = np.zeros(len(beta)); c[col] = 1; c[off:off + k] = b
                est = c @ beta; se = math.sqrt(c @ V @ c)
                rows.append(dict(analysis='size model', spec=name, gamma=g, type=t, estimate=math.exp(est),
                                 lo=math.exp(est - 1.96 * se), hi=math.exp(est + 1.96 * se)))
    for t in ('enclave', 'mixed', 'native', 'all'):
        B = A if t == 'all' else A[A.type == t]
        for a, b in (('e50', 'e100'), ('e50', 'e_away')):
            dd = ((B[a] - B[b]) * 100)
            ok = dd.notna()
            m, se = cluster_mean(dd[ok].values, B.home_tract[ok].values)
            rows.append(dict(analysis='paired difference', spec='%s-%s, clustered by home tract' % (a, b), type=t,
                             estimate=m, lo=m - 1.96 * se, hi=m + 1.96 * se))
    for col in ('fb_home', 'e50', 'e100', 'e_away'):
        for t in ('enclave', 'mixed'):
            x = A.loc[A.type == t, col].dropna() * 100; xc = A.loc[x.index, 'home_tract']
            y = A.loc[A.type == 'native', col].dropna() * 100; yc = A.loc[y.index, 'home_tract']
            mx, sx = cluster_mean(x.values, xc.values); my, sy = cluster_mean(y.values, yc.values)
            d = mx - my; se = math.sqrt(sx ** 2 + sy ** 2)
            rows.append(dict(analysis='type difference', spec='%s, clustered by home tract' % col, type='%s-native' % t,
                             estimate=d, lo=d - 1.96 * se, hi=d + 1.96 * se))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(pub, 'activity_space_robustness_cpt60.csv'), index=False)
    with pd.option_context('display.width', 180, 'display.max_rows', 200):
        print(R.round(3).to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
