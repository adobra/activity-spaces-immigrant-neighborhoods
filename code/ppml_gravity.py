"""ppml_gravity.py - Poisson pseudo-maximum-likelihood gravity models of the relational strengths, with origin and
destination fixed effects, as a check on the tobit AME network regressions. Aggregates only.

Run:  python3 ppml_gravity.py THETA_CSV INPUTS_DIR OUT_CSV
  THETA_CSV   theta_397.csv (397 x 397 relational strengths; SafeGraph-derived, kept outside Dropbox)
  INPUTS_DIR  Analysis/ame/inputs (nodal_covariates.csv, dyadic_covariates.csv.gz)
  OUT_CSV     coefficients, dyad-robust standard errors and derived log odds ratios

Model: E[theta_jk] = exp(alpha_j + gamma_k + x_jk' beta) for the ordered pairs j != k, estimated by Poisson
pseudo-maximum likelihood (zeros kept, no censoring floor). The origin effects alpha_j absorb everything about the
origin tract (including its type and how much its residents travel), and the destination effects gamma_k everything
about the destination (its type, transit service, density, income and land area). With both, the types of tract
pairs are identified only through their interactions: with native tracts as the reference for origins and
destinations, the coefficients of the indicators E2E, E2M, M2E and M2M are log odds ratios, e.g.
    beta_E2E = log[(theta_E2E * theta_N2N) / (theta_E2N * theta_N2E)],
the factor by which connections within the enclave and native types exceed connections between them. Specification
(a) has only the pair types, specification (b) adds the logarithm of distance and of one plus the number of
commuters (standardized over the ordered pairs, as in the AME models).
Standard errors are dyad-robust (Aronow, Samii and Assenova 2015): the scores of all pairs that share a tract are
allowed to be correlated.
"""
import sys, os
import numpy as np
import pandas as pd


def demean(V, w, groups, tol=1e-11, maxit=5000):
    """Weighted within transformation for several sets of fixed effects by alternating projections."""
    V = V.copy()
    for it in range(maxit):
        delta = 0.0
        for g, ng in groups:
            sw = np.bincount(g, weights=w, minlength=ng)
            M = np.column_stack([np.bincount(g, weights=w * V[:, c], minlength=ng) for c in range(V.shape[1])]) / sw[:, None]
            V -= M[g]
            delta = max(delta, np.abs(M).max())
        if delta < tol:
            break
    return V


def ppml_fe(y, X, groups, maxit=200, tol=1e-10):
    mu = (y + y.mean()) / 2.0
    eta = np.log(mu)
    dev_old = np.inf
    for it in range(maxit):
        z = eta + (y - mu) / mu
        w = mu
        Z = demean(np.column_stack([z, X]), w, groups)
        zt, Xt = Z[:, 0], Z[:, 1:]
        XtW = Xt.T * w
        beta = np.linalg.solve(XtW @ Xt, XtW @ zt)
        eta = z - (zt - Xt @ beta)
        mu = np.exp(eta)
        dev = 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0) - (y - mu))
        if abs(dev - dev_old) / (abs(dev) + 0.1) < tol:
            break
        dev_old = dev
    # final within-transformed covariates at the final weights, for the variance
    Xt = demean(X, mu, groups)
    return beta, mu, Xt, it + 1


def dyad_robust(Xt, y, mu, o, d, n):
    S = Xt * (y - mu)[:, None]                       # score contributions
    bread = np.linalg.inv((Xt.T * mu) @ Xt)
    node = np.zeros((n, S.shape[1]))
    np.add.at(node, o, S); np.add.at(node, d, S)
    meat = node.T @ node
    # pairs of observations that share both tracts (an observation with itself and with its reverse) were counted twice
    key = np.minimum(o, d) * n + np.maximum(o, d)
    uk, inv = np.unique(key, return_inverse=True)
    D = np.zeros((uk.size, S.shape[1])); np.add.at(D, inv, S)
    meat -= D.T @ D
    return bread @ meat @ bread


def main(theta_csv, inputs, out_csv):
    T = pd.read_csv(theta_csv, dtype={'home_tract10': str}).set_index('home_tract10')
    T.columns = T.columns.astype(str)
    ids = list(T.index); n = len(ids)
    assert list(T.columns) == ids
    nod = pd.read_csv(os.path.join(inputs, 'nodal_covariates.csv'), dtype={'tract10': str}).set_index('tract10').loc[ids]
    dy = pd.read_csv(os.path.join(inputs, 'dyadic_covariates.csv.gz'), dtype={'home_tract10': str, 'dest_tract10': str})
    pos = {g: i for i, g in enumerate(ids)}
    Th = T.values
    o, d = np.nonzero(~np.eye(n, dtype=bool))
    y = Th[o, d]
    dist = np.full((n, n), np.nan); comm = np.zeros((n, n))
    oi = dy.home_tract10.map(pos).values; di = dy.dest_tract10.map(pos).values
    ok = ~(np.isnan(oi.astype(float)) | np.isnan(di.astype(float)))
    dist[oi[ok].astype(int), di[ok].astype(int)] = dy.dist_km.values[ok]
    comm[oi[ok].astype(int), di[ok].astype(int)] = dy.commuters.values[ok]
    ld = np.log(dist[o, d]); lc = np.log1p(comm[o, d])
    assert np.isfinite(ld).all()
    z = lambda v: (v - v.mean()) / v.std(ddof=1)
    typ = nod.group.map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    to, td = typ[o], typ[d]
    inter = {k: ((to == k[0]) & (td == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')}
    groups = [(o, n), (d, n)]
    rows = []
    for spec, cols in (('(a) pair types', {}), ('(b) pair types, distance, commuters', {'dist': z(ld), 'comm': z(lc)})):
        names = list(inter) + list(cols)
        X = np.column_stack([inter[k] for k in inter] + [cols[k] for k in cols])
        beta, mu, Xt, its = ppml_fe(y, X, groups)
        V = dyad_robust(Xt, y, mu, o, d, n)
        L = {'LOR enclave-native (E2E - E2N - N2E)': {'E2E': 1},
             'LOR mixed-native (M2M - M2N - N2M)': {'M2M': 1},
             'LOR enclave-mixed (E2E + M2M - E2M - M2E)': {'E2E': 1, 'M2M': 1, 'E2M': -1, 'M2E': -1}}
        for k, b in zip(names, beta):
            se = np.sqrt(V[names.index(k), names.index(k)])
            rows.append(dict(spec=spec, term=k, estimate=b, se=se, lo=b - 1.96 * se, hi=b + 1.96 * se, iterations=its))
        for lab, c in L.items():
            cv = np.array([c.get(k, 0) for k in names], float)
            b = cv @ beta; se = np.sqrt(cv @ V @ cv)
            rows.append(dict(spec=spec, term=lab, estimate=b, se=se, lo=b - 1.96 * se, hi=b + 1.96 * se, iterations=its))
    R = pd.DataFrame(rows)
    R.to_csv(out_csv, index=False)
    with pd.option_context('display.width', 160):
        print(R.round(3).to_string(index=False))
    print('pairs %d, zero %.3f' % (y.size, (y == 0).mean()))


if __name__ == '__main__':
    main(*sys.argv[1:4])
