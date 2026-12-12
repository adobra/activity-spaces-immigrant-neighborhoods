"""bootstrap_exposure.py - uncertainty and sensitivity of the neighborhood exposure measures (aggregates only).

Run:  python3 bootstrap_exposure.py OUTDIR PROJECT_DIR BENCH_CSV PUBDIR [B]
  OUTDIR       output folder of cpt_from_pings.py (cpt_shards/, kc_devices.csv, kc_tract_raster.json)
  PROJECT_DIR  the project folder (Analysis/ame/inputs/nodal_covariates.csv, Analysis/exposure/...)
  BENCH_CSV    benchmarks_by_tract.csv from robustness_tract.py (Eq 12 and calibrated benchmarks)
  PUBDIR       folder for the aggregate results
  B            bootstrap replicates (default 500)

Bootstrap: every device with at least one hour of assigned time gets a Poisson(1) weight, independently, and the
relational strengths of each home tract are recomputed as the weighted average of its residents' individual proportional
times (60-minute gap threshold). The benchmarks and the census shares are held fixed. Percentile intervals (2.5% and
97.5%) are reported for the measures of Tables 4 and 5 and the shares of time away from home by destination type.
Variants (point estimates): gap thresholds of 30 minutes and minimum assigned time of 5, 10 and 25 hours.
"""
import sys, os, glob, json
import numpy as np
import pandas as pd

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


class Measures:
    def __init__(self, proj, bench, geo):
        nod = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'), dtype={'tract10': str})
        ex = pd.read_csv(os.path.join(proj, 'Analysis', 'exposure', 'tract_exposure_measures.csv'), dtype={'tract10': str}).set_index('tract10')
        self.ids = list(nod.tract10)
        self.pos = np.array([geo.index(g) for g in self.ids])
        ex = ex.loc[self.ids]
        self.pi = ex.pi.values; self.pop = ex['pop'].values.astype(float); self.fb = ex.fb.values.astype(float)
        self.nb = self.pop - self.fb
        self.g = nod.group.values
        b = pd.read_csv(bench, dtype={'tract10': str}).set_index('tract10').loc[self.ids]
        self.b12 = b.benchmark_eq12.values; self.bco = b.benchmark_calibrated_out.values; self.bci = b.benchmark_calibrated_in.values
        n = len(self.ids); self.off = ~np.eye(n, dtype=bool)
        self.res_gap = self.county(self.pi)[2]

    def county(self, E):
        I = (self.fb * E).sum() / self.fb.sum(); X = (self.nb * E).sum() / self.nb.sum()
        return I, X, I - X

    def __call__(self, theta_full):
        th = theta_full[np.ix_(self.pos, self.pos)]
        th = th / th.sum(1, keepdims=True)
        pi, off = self.pi, self.off
        act = th @ pi
        A = th * off
        away = (A @ pi) / A.sum(1)
        home = np.diag(th)
        w = self.pop[:, None] * th                                     # w_kj: time of tract k's residents in j
        W = w * off
        comp_in = (W * pi[:, None]).sum(0) / W.sum(0)
        r = {}
        for lab, E in (('act', act), ('away', away)):
            for t in ('enclave', 'mixed', 'native'):
                r['%s_%s' % (lab, t)] = E[self.g == t].mean()
            r['%s_EN' % lab] = r['%s_enclave' % lab] - r['%s_native' % lab]
            I, X, gap = self.county(E)
            r['%s_I' % lab], r['%s_X' % lab], r['%s_gap' % lab] = I, X, gap
            r['%s_rel' % lab] = gap / self.res_gap
        for t in ('enclave', 'mixed', 'native'):
            m = self.g == t
            r['home_%s' % t] = home[m].mean()
            r['in_%s' % t] = comp_in[m].mean()
            r['dep12_out_%s' % t] = (away - self.b12)[m].mean(); r['dep12_in_%s' % t] = (comp_in - self.b12)[m].mean()
            r['depcal_out_%s' % t] = (away - self.bco)[m].mean(); r['depcal_in_%s' % t] = (comp_in - self.bci)[m].mean()
            Am = A[m]
            for u in ('enclave', 'mixed', 'native'):
                r['trip_%s_%s' % (t, u)] = (Am[:, self.g == u].sum(1) / Am.sum(1)).mean()
        return r


def theta_from(w_dev, inv, K, S, tot, homes, ng, min_hours=1.0):
    ok = (tot / 3600 >= min_hours) & (homes >= 0)
    mu = S / tot[inv]
    sel = ok[inv]
    wv = w_dev[inv][sel]
    num = np.zeros((ng, ng)); np.add.at(num, (homes[inv][sel], K[sel]), wv * mu[sel])
    den = np.bincount(homes[ok], weights=w_dev[ok], minlength=ng)
    return num / np.maximum(den, 1e-12)[:, None]


def main(out, proj, bench, pub, B=500):
    os.makedirs(pub, exist_ok=True)
    geo, ud, inv, K, S, tot, homes = load(out, 60)
    homes = np.asarray(homes, dtype=np.int64)
    ng = len(geo)
    M = Measures(proj, bench, geo)
    one = np.ones(ud.size)
    point = M(theta_from(one, inv, K, S, tot, homes, ng))
    rng = np.random.default_rng(2026)
    reps = []
    for b in range(B):
        w = rng.poisson(1.0, ud.size).astype(float)
        reps.append(M(theta_from(w, inv, K, S, tot, homes, ng)))
    Rp = pd.DataFrame(reps)
    ci = pd.DataFrame({'estimate': pd.Series(point), 'lo': Rp.quantile(0.025), 'hi': Rp.quantile(0.975), 'se': Rp.std()})
    ci.to_csv(os.path.join(pub, 'bootstrap_exposure_cpt60.csv'))
    # variants
    var = {'tau60_min1h': point}
    for mh in (5, 10, 25):
        var['tau60_min%dh' % mh] = M(theta_from(one, inv, K, S, tot, homes, ng, min_hours=mh))
        var['tau60_min%dh' % mh]['devices'] = int(((tot / 3600 >= mh) & (homes >= 0) & np.isin(homes, M.pos)).sum())
    var['tau60_min1h']['devices'] = int(((tot / 3600 >= 1) & np.isin(homes, M.pos)).sum())
    geo30, ud30, inv30, K30, S30, tot30, homes30 = load(out, 30)
    homes30 = np.asarray(homes30, dtype=np.int64)
    var['tau30_min1h'] = M(theta_from(np.ones(ud30.size), inv30, K30, S30, tot30, homes30, ng))
    var['tau30_min1h']['devices'] = int(((tot30 / 3600 >= 1) & np.isin(homes30, M.pos)).sum())
    pd.DataFrame(var).to_csv(os.path.join(pub, 'exposure_variants_cpt.csv'))
    with pd.option_context('display.width', 160, 'display.max_rows', 200):
        print((ci * 100).round(2).to_string())
        print(pd.DataFrame(var).round(4).to_string())


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 500)
