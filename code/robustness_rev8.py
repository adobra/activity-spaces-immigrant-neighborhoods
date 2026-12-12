"""robustness_rev8.py - further checks of the neighborhood-level results (aggregates only).

Run:  python3 robustness_rev8.py THETA_CSV PROJECT_DIR NP_OD_TOTAL THETA0_NPZ OUT_DIR
  THETA_CSV    theta_397.csv (397 x 397 relational strengths; SafeGraph-derived, kept outside Dropbox)
  PROJECT_DIR  the project folder (Analysis/ame/inputs, Analysis/exposure, Data/acs)
  NP_OD_TOTAL  Neighborhood Patterns Plus flows by home and destination tract, 2019 total
  THETA0_NPZ   relational strengths without a gap threshold (theta_cpt0.npz, kept outside Dropbox)
  OUT_DIR      folder for the aggregate results (robustness_rev8.json, ppml_gravity_rev8.csv,
               benchmarks_by_tract_rev8.csv)
  PART         optional: 'ppml:I:J' fits PPML source I, specification J and caches it in ~/rob8_cache;
               'rest' uses the cached fits and runs everything else; default 'all' runs everything

1. PPML gravity models (origin and destination fixed effects, dyad-robust standard errors), for both mobility sources:
   (a) pair types; (a2) pair types and the distance spline; (b) plus log(1 + commuters); (c) plus the absolute
   differences in log median household income and log population density; (d) plus the difference in racial and
   ethnic composition (dissimilarity of the shares of five groups: non-Hispanic white, Black, Asian, other or
   several races, and Hispanic, ACS B03002); (e0) the controls of (c) and the absolute difference in the foreign-born
   share instead of the pair types; (e) (e0) plus the racial and ethnic dissimilarity.
2. Benchmarks for time away from home: the gravity model of the main text (distance spline, log population and
   log(1 + jobs) of the destination, origin fixed effects), the same without jobs, the same with distance only, and
   the inverse-distance weights with exponents 0.5 to 3. For each: the foreign-born share of the places residents
   would go to (outward), and of the home tracts of the visitors a tract would receive (inward). The inward benchmark
   keeps each origin's observed time away from home, p_k (1 - theta_kk), and spreads it over destinations by the
   benchmark, so that it is weighted like the observed inward share.
3. Out-degree (share of assigned time outside the home tract): enclave-native difference, unadjusted and adjusted
   for the log land area (and log density) of the tract, with heteroskedasticity-robust standard errors.
4. The top and bottom deciles of the foreign-born share in place of the quartiles.
5. Error in the ACS estimates: the foreign-born and total counts of every tract are drawn 1,000 times from normal
   distributions with the published margins of error (90% level), and the measures recomputed with the relational
   strengths and the benchmark held fixed.
6. Out-degrees and in-degrees by type without a gap threshold.
"""
import sys, os, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ppml_gravity import ppml_fe, dyad_robust
from robustness_tract import ns_basis, od_matrix, county


def ols_hc1(y, X):
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ b; n, k = X.shape
    bread = np.linalg.inv(X.T @ X)
    V = bread @ ((X * e[:, None] ** 2).T @ X) @ bread * n / (n - k)
    return b, V


def main(theta_csv, proj, np_total, theta0, out, part='all'):
    os.makedirs(out, exist_ok=True)
    cache = os.path.join(os.path.expanduser('~'), 'rob8_cache'); os.makedirs(cache, exist_ok=True)
    T = pd.read_csv(theta_csv, dtype={'home_tract10': str}).set_index('home_tract10')
    T.columns = T.columns.astype(str)
    ids = list(T.index); n = len(ids); Th = T.values
    Th = Th / Th.sum(1, keepdims=True)
    nod = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'),
                      dtype={'tract10': str}).set_index('tract10').loc[ids]
    dy = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'dyadic_covariates.csv.gz'),
                     dtype={'home_tract10': str, 'dest_tract10': str})
    ex = pd.read_csv(os.path.join(proj, 'Analysis', 'exposure', 'tract_exposure_measures.csv'),
                     dtype={'tract10': str}).set_index('tract10').loc[ids]
    acs = os.path.join(proj, 'Data', 'acs')
    pos = {g: i for i, g in enumerate(ids)}
    D = np.full((n, n), np.nan); C = np.zeros((n, n))
    oi = dy.home_tract10.map(pos); di = dy.dest_tract10.map(pos); ok = oi.notna() & di.notna()
    D[oi[ok].astype(int), di[ok].astype(int)] = dy.dist_km[ok]; C[oi[ok].astype(int), di[ok].astype(int)] = dy.commuters[ok]
    o, d = np.nonzero(~np.eye(n, dtype=bool))
    pi = ex.pi.values; pop = ex['pop'].values.astype(float); fb = ex.fb.values.astype(float); nb = pop - fb
    typ = nod.group.map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    G = {k: typ == k for k in 'EMN'}
    z = lambda v: (v - v.mean()) / v.std(ddof=1)
    R = {}

    # racial and ethnic composition (ACS B03002)
    r3 = pd.read_csv(os.path.join(acs, 'B03002_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str}).set_index('GEOID').loc[ids]
    tot3 = r3.B03002_001E.values.astype(float)
    grp = {'white': r3.B03002_003E.values, 'black': r3.B03002_004E.values, 'asian': r3.B03002_006E.values,
           'hispanic': r3.B03002_012E.values}
    grp['other'] = tot3 - sum(grp.values())
    S3 = np.column_stack([np.asarray(v, float) / tot3 for v in grp.values()])
    drace = 0.5 * np.abs(S3[o] - S3[d]).sum(1)
    dpi = np.abs(pi[o] - pi[d])
    R['race'] = dict(groups=list(grp), share_by_type={k: dict(zip(grp, S3[G[k]].mean(0).round(4).tolist())) for k in 'EMN'},
                     corr_dpi_drace=float(np.corrcoef(dpi, drace)[0, 1]),
                     corr_pi_white=float(np.corrcoef(pi, S3[:, 0])[0, 1]),
                     mean_drace=float(drace.mean()))

    # ---- 1. PPML ---------------------------------------------------------------------------------------------------
    ld = np.log(D[o, d]); lc = np.log1p(C[o, d])
    Bd, knots = ns_basis(ld, 4)
    inter = {k: ((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')}
    dinc = np.abs(np.log(nod.mhi.values)[o] - np.log(nod.mhi.values)[d])
    ddens = np.abs(np.log(nod.density.values)[o] - np.log(nod.density.values)[d])
    L = {'psi_EN': {'E2E': 1}, 'psi_MN': {'M2M': 1}, 'psi_EM': {'E2E': 1, 'M2M': 1, 'E2M': -1, 'M2E': -1}}
    spl = {'ns%d' % j: Bd[:, j] for j in range(Bd.shape[1])}
    ctl = spl | {'comm': z(lc), 'dinc': z(dinc), 'ddens': z(ddens)}
    specs = {'(a) pair types': (True, {}),
             '(a2) + distance spline': (True, spl),
             '(b) + commuters': (True, spl | {'comm': z(lc)}),
             '(c) + income and density differences': (True, ctl),
             '(d) + racial and ethnic dissimilarity': (True, ctl | {'drace': z(drace)}),
             '(e0) foreign-born difference, no pair types': (False, ctl | {'dpi': z(dpi)}),
             '(e) foreign-born and racial differences, no pair types': (False, ctl | {'dpi': z(dpi), 'drace': z(drace)})}
    V_np = od_matrix(np_total, ids)
    Vs = V_np * (~np.eye(n, dtype=bool)); Vs = Vs / Vs.sum(1, keepdims=True)
    sources = {'SafeGraph': Th[o, d], 'Neighborhood Patterns Plus': Vs[o, d]}
    rows = []
    jobs_ = [(si, sj) for si in range(len(sources)) for sj in range(len(specs))]
    if part.startswith('ppml:'):
        jobs_ = [tuple(int(v) for v in part.split(':')[1:3])]
    for si, sj in jobs_:
        src, y = list(sources.items())[si]
        spec, (pt, cols) = list(specs.items())[sj]
        cf = os.path.join(cache, 'ppml_%d_%d.json' % (si, sj))
        if part == 'rest':
            if not os.path.exists(cf):
                raise SystemExit('missing ' + cf)
            rows += json.load(open(cf)); continue
        if True:
            r0 = len(rows)
            names = (list(inter) if pt else []) + list(cols)
            X = np.column_stack(([inter[k] for k in inter] if pt else []) + [cols[k] for k in cols])
            beta, mu, Xt, its = ppml_fe(y, X, [(o, n), (d, n)])
            V = dyad_robust(Xt, y, mu, o, d, n)
            if pt:
                for lab, c in L.items():
                    cv = np.array([c.get(k, 0) for k in names], float)
                    b = cv @ beta; se = np.sqrt(cv @ V @ cv)
                    rows.append(dict(source=src, spec=spec, term=lab, estimate=b, se=se, lo=b - 1.96 * se, hi=b + 1.96 * se))
            for k in ('comm', 'dinc', 'ddens', 'drace', 'dpi'):
                if k in names:
                    i = names.index(k); se = np.sqrt(V[i, i])
                    rows.append(dict(source=src, spec=spec, term=k, estimate=beta[i], se=se,
                                     lo=beta[i] - 1.96 * se, hi=beta[i] + 1.96 * se))
            json.dump([{k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in r.items()} for r in rows[r0:]],
                      open(cf, 'w'))
    if part.startswith('ppml:'):
        print(pd.DataFrame(rows).round(3).to_string(index=False)); return
    P = pd.DataFrame(rows); P.to_csv(os.path.join(out, 'ppml_gravity_rev8.csv'), index=False)
    # the foreign-born difference between a typical enclave and a typical native tract, in standard deviations of dpi
    R['dpi_sd'] = float(dpi.std(ddof=1)); R['dpi_EN_typical'] = float(pi[G['E']].mean() - pi[G['N']].mean())
    R['drace_sd'] = float(drace.std(ddof=1))
    R['drace_EN_typical'] = float(0.5 * np.abs(S3[G['E']].mean(0) - S3[G['N']].mean(0)).sum())

    # ---- 2. benchmarks ---------------------------------------------------------------------------------------------
    jobs = nod.jobs_kc_residents.values.astype(float)
    A = Th * (~np.eye(n, dtype=bool)); A = A / A.sum(1, keepdims=True)          # away-from-home shares
    away = A @ pi
    wout = pop * (1 - np.diag(Th))                                              # each origin's time away from home
    Wobs = Th * pop[:, None] * (~np.eye(n, dtype=bool))
    comp_in = (Wobs * pi[:, None]).sum(0) / Wobs.sum(0)
    yb = A[o, d]
    bench = {}
    for lab, cols in (('gravity', [z(np.log(pop)[d]), z(np.log1p(jobs)[d])]), ('gravity_nojobs', [z(np.log(pop)[d])]),
                      ('gravity_distance', [])):
        Xb = np.column_stack([Bd] + cols)
        beta_b, mu_b, _, _ = ppml_fe(yb, Xb, [(o, n)])
        W = np.zeros((n, n)); W[o, d] = mu_b; W = W / W.sum(1, keepdims=True)
        grid = np.log(np.quantile(D[o, d], [0.25, 0.75]))
        Bg, _ = ns_basis(np.r_[ld, grid], 4, knots=knots)
        eta = Bg[-2:] @ beta_b[:Bd.shape[1]]
        bench[lab] = dict(W=W, elasticity=float((eta[1] - eta[0]) / (grid[1] - grid[0])),
                          coef_pop=float(beta_b[Bd.shape[1]]) if cols else None,
                          coef_jobs=float(beta_b[Bd.shape[1] + 1]) if len(cols) > 1 else None)
    for a in (0.5, 1.0, 1.5, 2.0, 3.0):
        Wd = np.zeros((n, n)); Wd[o, d] = pop[d] * np.maximum(D[o, d], 0.1) ** (-a); Wd = Wd / Wd.sum(1, keepdims=True)
        bench['invdist_%.1f' % a] = dict(W=Wd)
    Ia, Xa, gapa = county(away, fb, nb); Ir, Xr, gapr = county(pi, fb, nb)
    old = pd.read_csv(os.path.join(out, 'benchmarks_by_tract.csv'), dtype={'tract10': str}).set_index('tract10').loc[ids]
    R['checks'] = dict(away_vs_file=float(np.abs(away - ex.away.values).max()),
                       comp_in_vs_file=float(np.abs(comp_in - ex.comp_in.values).max()),
                       gravity_out_vs_file=float(np.abs(bench['gravity']['W'] @ pi - old.benchmark_calibrated_out.values).max()))
    R['observed'] = dict(away_E=float(away[G['E']].mean()), away_M=float(away[G['M']].mean()), away_N=float(away[G['N']].mean()),
                         gap=float(gapa), residence_gap=float(gapr),
                         trips={g: {h: float(A[np.ix_(G[g], G[h])].sum(1).mean()) for h in 'EMN'} for g in 'EMN'},
                         in_E=float(comp_in[G['E']].mean()), in_M=float(comp_in[G['M']].mean()), in_N=float(comp_in[G['N']].mean()))
    R['benchmarks'] = {}
    Bt = {'tract10': ids}
    for lab, b in bench.items():
        W = b['W']
        bo = W @ pi
        Win_new = W * wout[:, None]; bi_new = (Win_new * pi[:, None]).sum(0) / Win_new.sum(0)
        Win_old = W * pop[:, None]; bi_old = (Win_old * pi[:, None]).sum(0) / Win_old.sum(0)
        I, X, gap = county(bo, fb, nb)
        do_, di_ = away - bo, comp_in - bi_new
        r = dict(E=float(bo[G['E']].mean()), M=float(bo[G['M']].mean()), N=float(bo[G['N']].mean()), gap=float(gap),
                 obs_over_bench_gap=float(gapa / gap - 1), bench_over_res_gap=float(gap / gapr))
        for k in 'EMN':
            r['out_' + k] = float(do_[G[k]].mean()); r['in_' + k] = float(di_[G[k]].mean())
            r['in_old_' + k] = float((comp_in - bi_old)[G[k]].mean()); r['inward_' + k] = float(bi_new[G[k]].mean())
            r['inward_old_' + k] = float(bi_old[G[k]].mean())
        r.update(sign_out_E=int((do_[G['E']] > 0).sum()), sign_in_E=int((di_[G['E']] > 0).sum()),
                 sign_out_N=int((do_[G['N']] < 0).sum()), sign_in_N=int((di_[G['N']] < 0).sum()),
                 corr_out_in=float(np.corrcoef(do_, di_)[0, 1]),
                 corr_out_in_old=float(np.corrcoef(do_, comp_in - bi_old)[0, 1]),
                 trips={g: {h: float(W[np.ix_(G[g], G[h])].sum(1).mean()) for h in 'EMN'} for g in 'EMN'})
        for k in ('elasticity', 'coef_pop', 'coef_jobs'):
            if k in b:
                r[k] = b[k]
        R['benchmarks'][lab] = r
        Bt[lab + '_out'] = bo; Bt[lab + '_in'] = bi_new
    pd.DataFrame(Bt).to_csv(os.path.join(out, 'benchmarks_by_tract_rev8.csv'), index=False)

    # ---- 3. out-degree and tract size ------------------------------------------------------------------------------
    outd = 1 - np.diag(Th)
    one = np.ones(n); e_ = G['E'].astype(float); m_ = G['M'].astype(float)
    lland = z(np.log(nod.land_km2.values)); ldens = z(np.log(nod.density.values))
    od = {}
    for lab, X in (('unadjusted', np.column_stack([one, e_, m_])), ('land', np.column_stack([one, e_, m_, lland])),
                   ('land_density', np.column_stack([one, e_, m_, lland, ldens]))):
        b, V = ols_hc1(outd, X)
        od[lab] = dict(EN=float(b[1]), lo=float(b[1] - 1.96 * np.sqrt(V[1, 1])), hi=float(b[1] + 1.96 * np.sqrt(V[1, 1])),
                       MN=float(b[2]))
        if X.shape[1] > 3:
            od[lab]['land_per_sd'] = float(b[3]); od[lab]['land_lo'] = float(b[3] - 1.96 * np.sqrt(V[3, 3]))
            od[lab]['land_hi'] = float(b[3] + 1.96 * np.sqrt(V[3, 3]))
    od['means'] = {k: float(outd[G[k]].mean()) for k in 'EMN'}
    od['land_km2_mean'] = {k: float(nod.land_km2.values[G[k]].mean()) for k in 'EMN'}
    od['land_km2_median'] = {k: float(np.median(nod.land_km2.values[G[k]])) for k in 'EMN'}
    R['out_degree'] = od

    # ---- 4. deciles ------------------------------------------------------------------------------------------------
    Wg = bench['gravity']['W']; bo = Wg @ pi
    Win = Wg * wout[:, None]; bi = (Win * pi[:, None]).sum(0) / Win.sum(0)
    q10, q25, q75, q90 = np.quantile(pi, [0.1, 0.25, 0.75, 0.9])
    dec = {}
    for lab, m in (('top_decile', pi >= q90), ('top_quartile', G['E']), ('bottom_quartile', G['N']), ('bottom_decile', pi <= q10)):
        dec[lab] = dict(tracts=int(m.sum()), res=float(pi[m].mean()), away=float(away[m].mean()), bench=float(bo[m].mean()),
                        dep_out=float((away - bo)[m].mean()), dep_in=float((comp_in - bi)[m].mean()),
                        out_degree=float(outd[m].mean()),
                        trips_to_top_decile=float(A[np.ix_(m, pi >= q90)].sum(1).mean()),
                        bench_trips_to_top_decile=float(Wg[np.ix_(m, pi >= q90)].sum(1).mean()))
    dec['cutoffs'] = dict(q10=float(q10), q25=float(q25), q75=float(q75), q90=float(q90))
    R['deciles'] = dec

    # ---- 5. ACS margins of error -----------------------------------------------------------------------------------
    b2 = pd.read_csv(os.path.join(acs, 'B05002_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str}).set_index('GEOID').loc[ids]
    tot, tot_m = b2.B05002_001E.values.astype(float), b2.B05002_001M.fillna(0).values.astype(float)
    fbe, fbe_m = b2.B05002_013E.values.astype(float), b2.B05002_013M.fillna(0).values.astype(float)
    R['acs_check'] = dict(max_abs_pi_diff=float(np.abs(fbe / tot - pi).max()), max_abs_fb_diff=float(np.abs(fbe - fb).max()),
                          median_moe_fb_share=float(np.median(fbe_m / np.maximum(fbe, 1))))
    rng = np.random.default_rng(2027)
    sims = []
    for s in range(1000):
        t_ = np.maximum(tot + rng.normal(0, 1, n) * tot_m / 1.645, 1)
        f_ = np.clip(fbe + rng.normal(0, 1, n) * fbe_m / 1.645, 0, t_)
        p_ = f_ / t_; n_ = t_ - f_
        aw = A @ p_; bo_ = Wg @ p_
        _, _, g_res = county(p_, f_, n_); _, _, g_away = county(aw, f_, n_); _, _, g_b = county(bo_, f_, n_)
        q1_, q3_ = np.quantile(p_, [0.25, 0.75])
        t2 = np.where(p_ > q3_, 'E', np.where(p_ <= q1_, 'N', 'M'))
        Win_ = Wg * wout[:, None]; bi_ = (Win_ * p_[:, None]).sum(0) / Win_.sum(0)
        Wo_ = Th * pop[:, None] * (~np.eye(n, dtype=bool)); ci_ = (Wo_ * p_[:, None]).sum(0) / Wo_.sum(0)
        sims.append(dict(res_gap=g_res, away_gap=g_away, bench_gap=g_b, obs_over_bench=g_away / g_b - 1,
                         away_EN=aw[G['E']].mean() - aw[G['N']].mean(),
                         away_EN_reclass=aw[t2 == 'E'].mean() - aw[t2 == 'N'].mean(),
                         dep_out_E=(aw - bo_)[G['E']].mean(), dep_out_N=(aw - bo_)[G['N']].mean(),
                         dep_in_E=(ci_ - bi_)[G['E']].mean(), dep_in_N=(ci_ - bi_)[G['N']].mean(),
                         reclassified=float((t2 != typ).mean()),
                         reclassified_EN=float(((t2 == 'E') != G['E']).sum() + ((t2 == 'N') != G['N']).sum())))
    Sm = pd.DataFrame(sims)
    R['acs_error'] = {c: dict(lo=float(Sm[c].quantile(.025)), hi=float(Sm[c].quantile(.975)), mean=float(Sm[c].mean()))
                      for c in Sm.columns}

    # ---- 6. no gap threshold ---------------------------------------------------------------------------------------
    z0 = np.load(theta0, allow_pickle=True)
    g0 = list(z0['geoids']); p0 = [g0.index(g) for g in ids]
    T0 = z0['theta'][np.ix_(p0, p0)]; T0 = T0 / T0.sum(1, keepdims=True)
    off = ~np.eye(n, dtype=bool)
    R['no_threshold'] = {'out_' + k: float((T0 * off).sum(1)[G[k]].mean()) for k in 'EMN'}
    R['no_threshold'].update({'in_' + k: float((T0 * off).sum(0)[G[k]].mean()) for k in 'EMN'})
    R['threshold60'] = {'out_' + k: float((Th * off).sum(1)[G[k]].mean()) for k in 'EMN'}
    R['threshold60'].update({'in_' + k: float((Th * off).sum(0)[G[k]].mean()) for k in 'EMN'})

    json.dump(R, open(os.path.join(out, 'robustness_rev8.json'), 'w'), indent=1)
    with pd.option_context('display.width', 200, 'display.max_rows', 300):
        print(P.round(3).to_string(index=False))
    print(json.dumps({k: v for k, v in R.items()}, indent=1)[:20000])


if __name__ == '__main__':
    main(*sys.argv[1:7])
