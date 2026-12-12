"""robustness_tract.py - checks of the neighborhood-level results (aggregates only).

Run:  python3 robustness_tract.py THETA_CSV PROJECT_DIR NP_OD_TOTAL NP_OD_MONTH OUT_DIR
  THETA_CSV    theta_397.csv (397 x 397 relational strengths; SafeGraph-derived, kept outside Dropbox)
  PROJECT_DIR  the project folder (Analysis/ame/inputs, Analysis/exposure, Data/tiger)
  NP_OD_*      Neighborhood Patterns Plus flows by home and destination tract, 2019 total and by month
  OUT_DIR      folder for the aggregate results (robustness_tract.json, ppml_gravity.csv, benchmarks_by_tract.csv)

1. Poisson pseudo-maximum-likelihood (PPML) gravity models with origin and destination fixed effects for the relational
   strengths of the ordered pairs of different tracts, and for the Neighborhood Patterns Plus shares of stopping
   devices. The pair types enter through the four interactions E2E, E2M, M2E and M2M (native tracts as the reference),
   whose coefficients are log odds ratios: psi_EN = log[(E2E x N2N) / (E2N x N2E)], and so on.
   (a) pair types only; (b) plus a natural spline in log distance (4 df) and log(1 + commuters); (c) plus the absolute
   differences between origin and destination in log median household income and in log population density.
2. A benchmark calibrated to the observed distance decay: a PPML model of the relational strengths of different tracts
   with origin fixed effects, a natural spline in log distance, and the log population and log(1 + jobs) of the
   destination, without composition. Its fitted shares give the foreign-born share of the places residents would go
   to (outward) and of the home tracts of the visitors a tract would receive (inward), as in Eqs (12) and (16).
   Also: the inverse-distance benchmark of Eq (12) with distance exponents 0.5 to 3.
3. The activity-space measure over all time with a common share of time in the home tract, h = 0.3 to 0.8.
4. Agreement between SafeGraph and Neighborhood Patterns Plus: levels, departures from each benchmark, January 2019.
5. Enclave tracts on the Eastside (east of Lake Washington) and elsewhere.
6. Departures from the two benchmarks in parts of the county (for the description of the map).
7. Co-national isolation (relative to the county share) by residence, in activity space, away from home, and under
   the inverse-distance and calibrated benchmarks, for the 15 most common countries of birth (ACS B05006 in
   PROJECT_DIR/Data/acs).
"""
import sys, os, json, zipfile, struct
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ppml_gravity import ppml_fe, dyad_robust, demean


def ns_basis(x, df, knots=None):
    """Natural cubic spline basis (truncated power form) with interior knots at quantiles; df columns."""
    x = np.asarray(x, float)
    if knots is None:
        q = np.linspace(0, 1, df + 1)
        knots = np.quantile(x, q)
    k = np.asarray(knots, float); lo, hi = k[0], k[-1]
    def d(j):
        return (np.maximum(x - k[j], 0) ** 3 - np.maximum(x - hi, 0) ** 3) / (hi - k[j])
    cols = [x - lo] + [d(j) - d(len(k) - 2) for j in range(len(k) - 2)]
    B = np.column_stack(cols)
    return (B - B.mean(0)) / B.std(0), knots


def tiger_points(zpath):
    z = zipfile.ZipFile(zpath); nm = {n.rsplit('.', 1)[-1].lower(): n for n in z.namelist()}; dbf = z.read(nm['dbf'])
    nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12]); fields = []; off = 32
    while dbf[off] != 0x0D:
        dd = dbf[off:off + 32]; fields.append((dd[:11].split(b'\0')[0].decode(), dd[16])); off += 32
    rows = []
    for i in range(nrec):
        r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]; p = 1; rec = {}
        for name, ln in fields:
            rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
        rows.append((rec['GEOID'], float(rec['INTPTLAT']), float(rec['INTPTLON'])))
    return pd.DataFrame(rows, columns=['GEOID', 'lat', 'lon']).set_index('GEOID')


def county(E, fb, nb):
    I = (fb * E).sum() / fb.sum(); X = (nb * E).sum() / nb.sum()
    return I, X, I - X


def od_matrix(path, ids, month=None):
    od = pd.read_csv(path, dtype={'home_tract10': str, 'dest_tract10': str, 'month': str})
    if month is not None:
        od = od[od['month'].astype(str) == month]
    od = od[od.home_tract10.isin(ids) & od.dest_tract10.isin(ids)]
    ix = {g: i for i, g in enumerate(ids)}
    V = np.zeros((len(ids), len(ids)))
    np.add.at(V, (od.home_tract10.map(ix).values, od.dest_tract10.map(ix).values), od.visitors.values)
    return V


def main(theta_csv, proj, np_total, np_month, out):
    os.makedirs(out, exist_ok=True)
    T = pd.read_csv(theta_csv, dtype={'home_tract10': str}).set_index('home_tract10')
    T.columns = T.columns.astype(str)
    ids = list(T.index); n = len(ids); Th = T.values
    nod = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'),
                      dtype={'tract10': str}).set_index('tract10').loc[ids]
    dy = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'dyadic_covariates.csv.gz'),
                     dtype={'home_tract10': str, 'dest_tract10': str})
    ex = pd.read_csv(os.path.join(proj, 'Analysis', 'exposure', 'tract_exposure_measures.csv'),
                     dtype={'tract10': str}).set_index('tract10').loc[ids]
    pts = tiger_points(os.path.join(proj, 'Data', 'tiger', 'tl_2019_53_tract.zip')).loc[ids]
    pos = {g: i for i, g in enumerate(ids)}
    D = np.full((n, n), np.nan); C = np.zeros((n, n))
    oi = dy.home_tract10.map(pos); di = dy.dest_tract10.map(pos); ok = oi.notna() & di.notna()
    D[oi[ok].astype(int), di[ok].astype(int)] = dy.dist_km[ok]; C[oi[ok].astype(int), di[ok].astype(int)] = dy.commuters[ok]
    o, d = np.nonzero(~np.eye(n, dtype=bool))
    pi = ex.pi.values; pop = ex['pop'].values.astype(float); fb = ex.fb.values.astype(float); nb = pop - fb
    typ = nod.group.map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    G = {'E': typ == 'E', 'M': typ == 'M', 'N': typ == 'N'}
    R = {}
    z = lambda v: (v - v.mean()) / v.std(ddof=1)
    ld = np.log(D[o, d]); lc = np.log1p(C[o, d])
    Bd, knots = ns_basis(ld, 4)
    inter = {k: ((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')}
    dinc = np.abs(np.log(nod.mhi.values)[o] - np.log(nod.mhi.values)[d])
    ddens = np.abs(np.log(nod.density.values)[o] - np.log(nod.density.values)[d])
    L = {'psi_EN': {'E2E': 1}, 'psi_MN': {'M2M': 1}, 'psi_EM': {'E2E': 1, 'M2M': 1, 'E2M': -1, 'M2E': -1}}

    # ---- 1. PPML gravity models -----------------------------------------------------------------------------------
    rows = []
    V_np = od_matrix(np_total, ids)
    Vs = V_np * (~np.eye(n, dtype=bool)); Vs = Vs / Vs.sum(1, keepdims=True)
    sources = {'SafeGraph relational strengths': Th[o, d], 'Neighborhood Patterns Plus shares': Vs[o, d]}
    specs = {'(a) pair types': {},
             '(b) + distance spline and commuters': {'ns%d' % j: Bd[:, j] for j in range(Bd.shape[1])} | {'comm': z(lc)},
             '(c) + income and density differences': {'ns%d' % j: Bd[:, j] for j in range(Bd.shape[1])} |
                                                     {'comm': z(lc), 'dinc': z(dinc), 'ddens': z(ddens)}}
    for src, y in sources.items():
        for spec, cols in specs.items():
            if src.startswith('Neighborhood') and spec.startswith('(c)'):
                continue
            names = list(inter) + list(cols)
            X = np.column_stack([inter[k] for k in inter] + [cols[k] for k in cols])
            beta, mu, Xt, its = ppml_fe(y, X, [(o, n), (d, n)])
            V = dyad_robust(Xt, y, mu, o, d, n)
            for lab, c in L.items():
                cv = np.array([c.get(k, 0) for k in names], float)
                b = cv @ beta; se = np.sqrt(cv @ V @ cv)
                rows.append(dict(source=src, spec=spec, term=lab, estimate=b, se=se, lo=b - 1.96 * se, hi=b + 1.96 * se))
            for k in ('comm', 'dinc', 'ddens'):
                if k in names:
                    i = names.index(k)
                    rows.append(dict(source=src, spec=spec, term=k, estimate=beta[i], se=np.sqrt(V[i, i]),
                                     lo=beta[i] - 1.96 * np.sqrt(V[i, i]), hi=beta[i] + 1.96 * np.sqrt(V[i, i])))
    P = pd.DataFrame(rows); P.to_csv(os.path.join(out, 'ppml_gravity.csv'), index=False)

    # ---- 2. benchmarks ------------------------------------------------------------------------------------------------
    jobs = nod.jobs_kc_residents.values.astype(float)
    Xb = np.column_stack([Bd, z(np.log(pop)[d]), z(np.log1p(jobs)[d])])
    yb = Th[o, d] / Th[o, d].reshape(n, n - 1).sum(1).repeat(n - 1)       # away-from-home shares
    beta_b, mu_b, _, _ = ppml_fe(yb, Xb, [(o, n)])
    W = np.zeros((n, n)); W[o, d] = mu_b; W = W / W.sum(1, keepdims=True)
    cal_out = W @ pi                                                       # outward: places residents would go to
    Win = W * pop[:, None]                                                 # predicted visitors from k to j (column j)
    cal_in = (Win * pi[:, None]).sum(0) / Win.sum(0)                       # inward: composition of predicted visitors
    # the fitted distance decay, as the elasticity of the predicted share with respect to distance at the median pair
    grid = np.log(np.quantile(D[o, d], [0.25, 0.5, 0.75]))
    Bg, _ = ns_basis(np.r_[ld, grid], 4, knots=knots)
    Bg = (Bg[-3:] * 1)  # standardized with the pooled data, close enough for a slope
    eta_g = Bg @ beta_b[:Bd.shape[1]]
    elastic = float((eta_g[2] - eta_g[0]) / (grid[2] - grid[0]))
    dist_a = {}
    for a in (0.5, 1.0, 1.5, 2.0, 3.0):
        Wd = np.zeros((n, n)); Wd[o, d] = pop[d] * np.maximum(D[o, d], 0.1) ** (-a); Wd = Wd / Wd.sum(1, keepdims=True)
        Ea = Wd @ pi
        I, Xx, gap = county(Ea, fb, nb)
        dist_a[str(a)] = dict(E=float(Ea[G['E']].mean()), M=float(Ea[G['M']].mean()), N=float(Ea[G['N']].mean()),
                              EN=float(Ea[G['E']].mean() - Ea[G['N']].mean()), gap=float(gap), I=float(I), X=float(Xx))
    I, Xx, gap = county(cal_out, fb, nb)
    away = ex.away.values; co = ex.comp_out.values; ci = ex.comp_in.values; dist = ex.dist.values
    Ia, Xa, gapa = county(away, fb, nb); Ir, Xr, gapr = county(pi, fb, nb)
    R['calibrated'] = dict(E=float(cal_out[G['E']].mean()), M=float(cal_out[G['M']].mean()), N=float(cal_out[G['N']].mean()),
                           EN=float(cal_out[G['E']].mean() - cal_out[G['N']].mean()), I=float(I), X=float(Xx), gap=float(gap),
                           rel_gap=float(gap / gapr), elasticity_at_quartiles=elastic,
                           inward_E=float(cal_in[G['E']].mean()), inward_N=float(cal_in[G['N']].mean()))
    R['away'] = dict(E=float(away[G['E']].mean()), N=float(away[G['N']].mean()), gap=float(gapa), rel_gap=float(gapa / gapr))
    R['residence_gap'] = float(gapr)
    R['inverse_distance_exponent'] = dist_a
    dep = {}
    for lab, bo, bi in (('eq12', dist, dist), ('calibrated', cal_out, cal_in)):
        do_, di_ = co - bo, ci - bi
        dep[lab] = dict(out_E=float(do_[G['E']].mean()), in_E=float(di_[G['E']].mean()),
                        out_N=float(do_[G['N']].mean()), in_N=float(di_[G['N']].mean()),
                        out_M=float(do_[G['M']].mean()), in_M=float(di_[G['M']].mean()),
                        sign_out_E=int((do_[G['E']] > 0).sum()), sign_in_E=int((di_[G['E']] > 0).sum()),
                        sign_out_N=int((do_[G['N']] < 0).sum()), sign_in_N=int((di_[G['N']] < 0).sum()),
                        corr_out_in=float(np.corrcoef(do_, di_)[0, 1]))
    R['departures'] = dep
    # time away by destination type under the calibrated benchmark (mean over tracts of each origin type)
    share = {}
    for g in 'EMN':
        share[g] = {h: float((W[np.ix_(G[g], G[h])].sum(1)).mean()) for h in 'EMN'}
    R['calibrated_time_away_by_type'] = share

    # ---- 3. common home share -----------------------------------------------------------------------------------------
    R['home_share'] = {}
    for h in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
        Eh = h * pi + (1 - h) * away
        Ih, Xh, gh = county(Eh, fb, nb)
        R['home_share'][str(h)] = dict(gap=float(gh), rel_gap=float(gh / gapr), EN=float(Eh[G['E']].mean() - Eh[G['N']].mean()))
    hs = ex.home_time.values
    R['home_share_observed'] = dict(mean=float(hs.mean()), weighted_by_pop=float((hs * pop).sum() / pop.sum()))

    # ---- 4. agreement with Neighborhood Patterns Plus --------------------------------------------------------------
    npa = ex.np_away.values
    R['validation'] = dict(corr_levels=float(np.corrcoef(away, npa)[0, 1]),
                           corr_sg_eq12=float(np.corrcoef(away, dist)[0, 1]), corr_np_eq12=float(np.corrcoef(npa, dist)[0, 1]),
                           corr_sg_cal=float(np.corrcoef(away, cal_out)[0, 1]), corr_np_cal=float(np.corrcoef(npa, cal_out)[0, 1]),
                           corr_dep_eq12=float(np.corrcoef(away - dist, npa - dist)[0, 1]),
                           corr_dep_cal=float(np.corrcoef(away - cal_out, npa - cal_out)[0, 1]))
    try:
        Vj = od_matrix(np_month, ids, month='2019-01')
        Vj = Vj * (~np.eye(n, dtype=bool)); Vj = Vj / Vj.sum(1, keepdims=True)
        npj = Vj @ pi
        R['validation']['corr_levels_january'] = float(np.corrcoef(away, npj)[0, 1])
        R['validation']['january_E'] = float(npj[G['E']].mean()); R['validation']['january_N'] = float(npj[G['N']].mean())
    except Exception as e:  # month column absent or named differently
        R['validation']['january_error'] = str(e)

    # ---- 5. enclave subtypes -------------------------------------------------------------------------------------------
    east = (pts.lon.values > -122.23) & (pts.lat.values > 47.50)
    sub = {}
    for lab, m in (('Eastside', G['E'] & east), ('elsewhere', G['E'] & ~east)):
        sub[lab] = dict(tracts=int(m.sum()), res=float(pi[m].mean()), away=float(away[m].mean()),
                        dep_eq12=float((away - dist)[m].mean()), dep_cal=float((away - cal_out)[m].mean()),
                        mhi=float(nod.mhi.values[m].mean()))
    R['enclave_subtypes'] = sub
    R['calibrated']['inward_M'] = float(cal_in[G['M']].mean())
    R['calibrated']['outward_M'] = float(cal_out[G['M']].mean())

    # ---- 6. departures from the two benchmarks in parts of the county (for the description of the map) ---------------
    lon, lat = pts.lon.values, pts.lat.values
    areas = {'Eastside (east of Lake Washington, north of 47.50)': east,
             'Vashon Island': (lon < -122.42) & (lat < 47.51),
             'West Seattle': (lon > -122.43) & (lon < -122.34) & (lat > 47.49) & (lat < 47.60),
             'Seattle north of the Ship Canal': (lon < -122.23) & (lat > 47.65) & (lat < 47.74),
             'central and southeast Seattle': (lon > -122.34) & (lon < -122.23) & (lat > 47.49) & (lat < 47.65),
             'south county (south of 47.49, west of -122.10)': (lat < 47.49) & (lon > -122.42) & (lon < -122.10),
             'southeast county (south of 47.49, east of -122.10)': (lat < 47.49) & (lon >= -122.10),
             'northeast county (east of -122.00, north of 47.49)': (lon >= -122.00) & (lat >= 47.49)}
    R['areas'] = {}
    for lab, m in areas.items():
        R['areas'][lab] = dict(tracts=int(m.sum()), dep_eq12=float(100 * (away - dist)[m].mean()),
                               dep_cal=float(100 * (away - cal_out)[m].mean()),
                               dep_cal_min=float(100 * (away - cal_out)[m].min()) if m.any() else None,
                               dep_cal_max=float(100 * (away - cal_out)[m].max()) if m.any() else None,
                               enclave=int((m & G['E']).sum()), native=int((m & G['N']).sum()))
    dc = 100 * (away - cal_out)
    R['dep_cal_extremes'] = dict(above2=int((dc > 2).sum()), below2=int((dc < -2).sum()), sd=float(dc.std()),
                                 q10=float(np.quantile(dc, .1)), q90=float(np.quantile(dc, .9)))

    # ---- 7. co-national isolation away from home under the two benchmarks -------------------------------------------
    acs_dir = os.path.join(proj, 'Data', 'acs')
    try:
        b6 = pd.read_csv(os.path.join(acs_dir, 'B05006_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str}).set_index('GEOID')
        lab = pd.read_csv(os.path.join(acs_dir, 'B05006_acs5_2019_tracts_53033_labels.csv'))
        leaf = {v: l.split('!!')[-1].rstrip(':') for v, l in zip(lab.variable, lab.label) if v.endswith('E')}
        skip = ('Other', 'n.e.c', 'Europe', 'Asia', 'Africa', 'America', 'Caribbean', 'Oceania', 'China',
                'United Kingdom, excl', 'England', 'Scotland', 'Azores')
        cand = {v: nm for v, nm in leaf.items() if v != 'B05006_001E' and not any(nm.startswith(s) or s in nm for s in skip)}
        cand['B05006_050E'] = 'China (excl. Hong Kong and Taiwan)'
        born = b6.loc[ids, list(cand)].fillna(0)
        top = born.sum().sort_values(ascending=False).head(15)
        Th_n = Th / Th.sum(1, keepdims=True)
        A_ = Th_n * (~np.eye(n, dtype=bool)); A_ = A_ / A_.sum(1, keepdims=True)
        Wd = np.zeros((n, n)); Wd[o, d] = pop[d] / np.maximum(D[o, d], 0.1); Wd = Wd / Wd.sum(1, keepdims=True)
        con = {}
        for v in top.index:
            nc = born[v].values.astype(float); pc = nc / pop; share = nc.sum() / pop.sum()
            iso = lambda M: float((nc * (M @ pc)).sum() / nc.sum() / share)
            con[cand[v]] = dict(residents=int(nc.sum()), residence=float((nc * pc).sum() / nc.sum() / share),
                                activity=iso(Th_n), away=iso(A_), eq12=iso(Wd), gravity=iso(W))
        R['conational'] = con
    except FileNotFoundError as e:
        R['conational_error'] = str(e)
    B = pd.DataFrame({'tract10': ids, 'benchmark_calibrated_out': cal_out, 'benchmark_calibrated_in': cal_in,
                      'benchmark_eq12': dist})
    B.to_csv(os.path.join(out, 'benchmarks_by_tract.csv'), index=False)
    json.dump(R, open(os.path.join(out, 'robustness_tract.json'), 'w'), indent=1)
    with pd.option_context('display.width', 180):
        print(P.round(3).to_string(index=False))
    print(json.dumps(R, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:6])
