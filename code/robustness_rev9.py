"""robustness_rev9.py - further checks of the neighborhood-level results (aggregates only).

Run:  python3 robustness_rev9.py THETA_CSV PROJECT_DIR OUT_JSON [PART]
  THETA_CSV    theta_397.csv (397 x 397 relational strengths; SafeGraph-derived, kept outside Dropbox)
  PROJECT_DIR  the project folder (Analysis/ame/inputs, Analysis/exposure, Data/tiger)
  OUT_JSON     results (robustness_rev9.json in Analysis/sensitivity)
  PART         optional: 'bands' (distance bands, levels, censoring, out-degree regression), 'ppml15' (gravity model
               for pairs within 15 km), 'subtypes' (gravity model with Eastside and other enclave tracts); default all.
               Each part adds its results to OUT_JSON.

1. Share of time away from home by band of distance (under 2, 2-5, 5-10, 10-20, and 20 km or more), observed and
   under each benchmark (the three fitted gravity models and inverse-distance weights with exponents 1, 1.5 and 2),
   mean over tracts and over the tracts of each type.
2. The mean over all 397 tracts of the departure of trips out from each benchmark, and the mean benchmark level.
3. Censored pairs (relational strength below 10^-6) and pairs without time, by type of pair.
4. Out-degree on the type of tract, the log land area and the log density (OLS, heteroskedasticity-robust): the
   coefficient of density net of land area.
5. PPML gravity model (b), pair types, distance spline and commuters, for the ordered pairs within 15 km.
6. PPML gravity model (b) with enclave tracts split into those east of Lake Washington and the others: log odds
   ratios of each subtype with native tracts.
"""
import sys, os, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ppml_gravity import ppml_fe, dyad_robust
from robustness_tract import ns_basis, tiger_points
from robustness_rev8 import ols_hc1


def main(theta_csv, proj, out_json, part='all'):
    R = json.load(open(out_json)) if os.path.exists(out_json) else {}
    T = pd.read_csv(theta_csv, dtype={'home_tract10': str}).set_index('home_tract10')
    T.columns = T.columns.astype(str)
    ids = list(T.index); n = len(ids); Th = T.values; Th = Th / Th.sum(1, keepdims=True)
    nod = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'),
                      dtype={'tract10': str}).set_index('tract10').loc[ids]
    dy = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'dyadic_covariates.csv.gz'),
                     dtype={'home_tract10': str, 'dest_tract10': str})
    ex = pd.read_csv(os.path.join(proj, 'Analysis', 'exposure', 'tract_exposure_measures.csv'),
                     dtype={'tract10': str}).set_index('tract10').loc[ids]
    pos = {g: i for i, g in enumerate(ids)}
    D = np.full((n, n), np.nan); C = np.zeros((n, n))
    oi = dy.home_tract10.map(pos); di = dy.dest_tract10.map(pos); ok = oi.notna() & di.notna()
    D[oi[ok].astype(int), di[ok].astype(int)] = dy.dist_km[ok]; C[oi[ok].astype(int), di[ok].astype(int)] = dy.commuters[ok]
    o, d = np.nonzero(~np.eye(n, dtype=bool))
    pi = ex.pi.values; pop = ex['pop'].values.astype(float)
    typ = nod.group.map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    G = {k: typ == k for k in 'EMN'}
    z = lambda v: (v - v.mean()) / v.std(ddof=1)
    ld = np.log(D[o, d]); lc = np.log1p(C[o, d])
    Bd, knots = ns_basis(ld, 4)
    A = Th * (~np.eye(n, dtype=bool)); A = A / A.sum(1, keepdims=True)
    away = A @ pi

    if part in ('all', 'bands'):
        jobs = nod.jobs_kc_residents.values.astype(float)
        yb = A[o, d]
        W = {}
        for lab, cols in (('gravity', [z(np.log(pop)[d]), z(np.log1p(jobs)[d])]), ('gravity_nojobs', [z(np.log(pop)[d])]),
                          ('gravity_distance', [])):
            beta_b, mu_b, _, _ = ppml_fe(yb, np.column_stack([Bd] + cols), [(o, n)])
            Wk = np.zeros((n, n)); Wk[o, d] = mu_b; W[lab] = Wk / Wk.sum(1, keepdims=True)
        for a in (1.0, 1.5, 2.0):
            Wd = np.zeros((n, n)); Wd[o, d] = pop[d] * np.maximum(D[o, d], 0.1) ** (-a); W['invdist_%.1f' % a] = Wd / Wd.sum(1, keepdims=True)
        edges = [0, 2, 5, 10, 20, np.inf]; labels = ['under 2 km', '2-5 km', '5-10 km', '10-20 km', '20 km or more']
        Dm = np.where(np.eye(n, dtype=bool), np.nan, D)
        band = {}
        for name, M in [('observed', A)] + list(W.items()):
            sh = {}
            for lo, hi, lab in zip(edges[:-1], edges[1:], labels):
                mk = (Dm >= lo) & (Dm < hi)
                s = np.where(mk, M, 0).sum(1)
                sh[lab] = dict(all=float(s.mean()), **{t: float(s[G[t]].mean()) for t in 'EMN'})
            band[name] = sh
        R['distance_bands'] = band
        # benchmark level over all tracts
        lev = {}
        for name, M in W.items():
            bo = M @ pi
            lev[name] = dict(mean_departure_all=float((away - bo).mean()), mean_benchmark=float(bo.mean()),
                             **{'mean_departure_' + t: float((away - bo)[G[t]].mean()) for t in 'EMN'})
        lev['observed_mean'] = float(away.mean())
        R['benchmark_level'] = lev
        # censoring by type of pair
        y = Th[o, d]
        cens = {}
        for s in ('E2E', 'E2M', 'E2N', 'M2E', 'M2M', 'M2N', 'N2E', 'N2M', 'N2N'):
            mk = (typ[o] == s[0]) & (typ[d] == s[2])
            cens[s] = dict(pairs=int(mk.sum()), censored=float((y[mk] < 1e-6).mean()), zero=float((y[mk] == 0).mean()))
        cens['all'] = dict(pairs=int(y.size), censored=float((y < 1e-6).mean()), zero=float((y == 0).mean()))
        R['censoring_by_pair_type'] = cens
        # out-degree on type, land area and density
        outd = 1 - np.diag(Th)
        X = np.column_stack([np.ones(n), G['E'].astype(float), G['M'].astype(float), z(np.log(nod.land_km2.values)),
                             z(np.log(nod.density.values))])
        b, V = ols_hc1(outd, X)
        se = np.sqrt(np.diag(V))
        R['out_degree_regression'] = dict(EN=float(b[1]), EN_lo=float(b[1] - 1.96 * se[1]), EN_hi=float(b[1] + 1.96 * se[1]),
                                          land=float(b[3]), land_lo=float(b[3] - 1.96 * se[3]), land_hi=float(b[3] + 1.96 * se[3]),
                                          density=float(b[4]), density_lo=float(b[4] - 1.96 * se[4]),
                                          density_hi=float(b[4] + 1.96 * se[4]))
        Xu = np.column_stack([np.ones(n), G['E'].astype(float), G['M'].astype(float)])
        bu, Vu = ols_hc1(outd, Xu)
        R['out_degree_unadjusted'] = dict(EN=float(bu[1]), lo=float(bu[1] - 1.96 * np.sqrt(Vu[1, 1])),
                                          hi=float(bu[1] + 1.96 * np.sqrt(Vu[1, 1])))

    L = {'psi_EN': {'E2E': 1}, 'psi_MN': {'M2M': 1}, 'psi_EM': {'E2E': 1, 'M2M': 1, 'E2M': -1, 'M2E': -1}}
    if part in ('all', 'ppml15'):
        keep = D[o, d] <= 15.0
        o2, d2 = o[keep], d[keep]
        y2 = Th[o2, d2]
        ld2 = np.log(D[o2, d2]); B2, _ = ns_basis(ld2, 4)
        inter = {k: ((typ[o2] == k[0]) & (typ[d2] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')}
        names = list(inter) + ['ns%d' % j for j in range(4)] + ['comm']
        X = np.column_stack([inter[k] for k in inter] + [B2[:, j] for j in range(4)] + [z(np.log1p(C[o2, d2]))])
        uo, oc = np.unique(o2, return_inverse=True); ud_, dc = np.unique(d2, return_inverse=True)
        allt, tc = np.unique(np.r_[o2, d2], return_inverse=True)
        beta, mu, Xt, its = ppml_fe(y2, X, [(oc, uo.size), (dc, ud_.size)])
        V = dyad_robust(Xt, y2, mu, tc[:o2.size], tc[o2.size:], allt.size)
        r = {'pairs': int(keep.sum()), 'share_of_time_away': float((A[o, d] * keep).sum() / A[o, d].sum())}
        for lab, c in L.items():
            cv = np.array([c.get(k, 0) for k in names], float); b = cv @ beta; se = np.sqrt(cv @ V @ cv)
            r[lab] = dict(estimate=float(b), lo=float(b - 1.96 * se), hi=float(b + 1.96 * se))
        R['ppml_within_15km'] = r

    if part in ('all', 'subtypes'):
        pts = tiger_points(os.path.join(proj, 'Data', 'tiger', 'tl_2019_53_tract.zip')).loc[ids]
        east = (pts.lon.values > -122.23) & (pts.lat.values > 47.50)
        t4 = np.where((typ == 'E') & east, 'X', typ)           # X: Eastside enclave tracts, E: other enclave tracts
        cats = ['X', 'E', 'M']
        inter = {}
        for a_ in cats:
            for b_ in cats:
                inter[a_ + '2' + b_] = ((t4[o] == a_) & (t4[d] == b_)).astype(float)
        names = list(inter) + ['ns%d' % j for j in range(4)] + ['comm']
        X = np.column_stack([inter[k] for k in inter] + [Bd[:, j] for j in range(4)] + [z(lc)])
        y = Th[o, d]
        beta, mu, Xt, its = ppml_fe(y, X, [(o, n), (d, n)])
        V = dyad_robust(Xt, y, mu, o, d, n)
        r = {'eastside_enclave_tracts': int(((typ == 'E') & east).sum()), 'other_enclave_tracts': int(((typ == 'E') & ~east).sum())}
        for lab, c in (('psi_eastside_native', {'X2X': 1}), ('psi_other_native', {'E2E': 1})):
            cv = np.array([c.get(k, 0) for k in names], float); b = cv @ beta; se = np.sqrt(cv @ V @ cv)
            r[lab] = dict(estimate=float(b), lo=float(b - 1.96 * se), hi=float(b + 1.96 * se))
        R['ppml_enclave_subtypes'] = r

    json.dump(R, open(out_json, 'w'), indent=1)
    print(json.dumps({k: R[k] for k in R if k in ('benchmark_level', 'censoring_by_pair_type', 'out_degree_regression',
                                                  'out_degree_unadjusted', 'ppml_within_15km', 'ppml_enclave_subtypes')}, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:5])
