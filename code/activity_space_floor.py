"""activity_space_floor.py - checks of the individual activity-space results
(aggregates only).

Run:  python3 activity_space_floor.py DEVICE_CSV_GZ OUTDIR PUBDIR
  DEVICE_CSV_GZ  activity_spaces_cpt60.csv.gz from activity_spaces.py (kept outside Dropbox)
  OUTDIR         output folder of cpt_from_pings.py (cpt_shards/), kept outside Dropbox
  PUBDIR         folder for the aggregate results (Analysis/activity_spaces)

1. The size of an activity space is at least one cell by construction. The size model of activity_spaces.py is
   refitted to the number of cells beyond the first (size - 1), with standard errors clustered by home tract.
2. The share of devices whose activity space is a single cell, by type of home tract, at levels 50, 75 and 95, with
   standard errors clustered by home tract.
3. Devices whose core activity space reaches their home tract (the 250 m cells that hold the first half of the
   device's assigned time include time in its SafeGraph home tract, as in home_cell_agreement.py): the differences in
   exposure between types of home tract, and the size model, for this subset.
Writes activity_space_floor_cpt60.json.
"""
import sys, os, glob, json, math
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from activity_space_tract_clustered import ns_basis, poisson_cluster, cluster_mean, cluster_diff, chi2_sf

MODEL_GAMMAS = np.arange(50, 96, 5)
TAU_GRID = [10, 15, 20, 30, 45, 60, 90, 120]


def size_model(A, offset_one=False):
    M = A[['dev', 'type', 'hours', 'dens', 'home_tract'] + ['s%d' % g for g in MODEL_GAMMAS]].melt(
        id_vars=['dev', 'type', 'hours', 'dens', 'home_tract'], var_name='lev', value_name='size')
    M['gamma'] = M.lev.str[1:].astype(float)
    Bs = ns_basis(M.gamma.values); k = Bs.shape[1]
    enc = (M.type == 'enclave').values.astype(float); mix = (M.type == 'mixed').values.astype(float)
    lh = np.log(M.hours.values); lh = (lh - lh.mean()) / lh.std()
    ld = np.log(M.dens.values); ld = (ld - ld.mean()) / ld.std()
    X = np.column_stack([np.ones(len(M)), enc, mix, Bs, enc[:, None] * Bs, mix[:, None] * Bs, lh, ld])
    y = M['size'].values.astype(float) - (1.0 if offset_one else 0.0)
    beta, V = poisson_cluster(y, X, M.home_tract.values)
    rr = {}
    for g in (50, 75, 95):
        b = ns_basis(np.array([float(g)]))[0]
        for t, col in (('enclave', 1), ('mixed', 2)):
            idx = [col] + [3 + k * (1 if t == 'enclave' else 2) + i for i in range(k)]
            c = np.zeros(len(beta)); c[idx[0]] = 1; c[idx[1:]] = b
            est = c @ beta; se = math.sqrt(c @ V @ c)
            rr['%s_%d' % (t, g)] = dict(rr=math.exp(est), lo=math.exp(est - 1.96 * se), hi=math.exp(est + 1.96 * se))
    idx = [1, 2] + list(range(3 + k, 3 + 3 * k))
    b = beta[idx]; W = V[np.ix_(idx, idx)]; w = float(b @ np.linalg.solve(W, b))
    return dict(rr=rr, wald_type=dict(chi2=w, df=len(idx), p=chi2_sf(w, len(idx))),
                mean_y=float(y.mean()), hours_factor=math.exp(beta[3 + 3 * k]), dens_factor=math.exp(beta[4 + 3 * k]))


def home_in_core(out, devs, home_by_dev, nodal_ids):
    """Whether the core activity space (the cells that hold the first half of the device's assigned time) has assigned
    time in the device's SafeGraph home tract, as in home_cell_agreement.py."""
    q = TAU_GRID.index(60)
    geo = json.load(open(os.path.join(out, 'kc_tract_raster.json')))['geoids']
    ok_tract = np.array([g in nodal_ids for g in geo])
    res = {}
    for p in sorted(glob.glob(os.path.join(out, 'cpt_shards', '*.npz'))):
        z = np.load(p)
        dev, cell, trc = z['g_dev'], z['g_cell'].astype(np.int64), z['g_tract'].astype(np.int64)
        sec = z['g_sec'][:, q].astype(np.float64)
        m = (sec > 0) & ok_tract[trc]
        dev, cell, trc, sec = dev[m], cell[m], trc[m], sec[m]
        h = home_by_dev.reindex(dev).values
        ok = ~np.isnan(h)
        dev, cell, trc, sec, h = dev[ok], cell[ok], trc[ok], sec[ok], h[ok].astype(np.int64)
        inhome = sec * (trc == h)
        key = dev * 200_000 + cell
        uk, inv = np.unique(key, return_inverse=True)
        csec = np.bincount(inv, weights=sec); chome = np.bincount(inv, weights=inhome)
        cdev = uk // 200_000
        o = np.lexsort((-csec, cdev)); cdev, csec, chome = cdev[o], csec[o], chome[o]
        ud, start, cnt = np.unique(cdev, return_index=True, return_counts=True)
        for dv, s0, n in zip(ud, start, cnt):
            if int(dv) not in devs:
                continue
            t = csec[s0:s0 + n]; hm = chome[s0:s0 + n]; tot = t.sum()
            k = min(int(np.searchsorted(np.cumsum(t) / tot, 0.5 - 1e-12)) + 1, n)
            res[int(dv)] = bool(hm[:k].sum() > 0)
    return pd.Series(res)


def type_differences(A):
    out = {}
    for col, name in (('fb_home', 'residence'), ('e50', 'core'), ('e100', 'full'), ('e_away', 'outside')):
        for a in ('enclave', 'mixed'):
            x = A.loc[A.type == a, ['home_tract', col]].dropna(); y = A.loc[A.type == 'native', ['home_tract', col]].dropna()
            dd, se = cluster_diff(x[col].values * 100, x.home_tract.values, y[col].values * 100, y.home_tract.values)
            out['%s_%s' % (a, name)] = dict(estimate=dd, lo=dd - 1.96 * se, hi=dd + 1.96 * se)
    for t in ('enclave', 'mixed', 'native'):
        B = A[A.type == t]
        for col in ('e50', 'e100', 'e_away', 'fb_home'):
            m, se = cluster_mean(B[col].dropna().values * 100, B.loc[B[col].notna(), 'home_tract'].values)
            out['mean_%s_%s' % (t, col)] = dict(estimate=m, lo=m - 1.96 * se, hi=m + 1.96 * se)
        d = B[['home_tract', 'e50', 'e_away']].dropna()
        m, se = cluster_mean((d.e50 - d.e_away).values * 100, d.home_tract.values)
        out['core_minus_outside_%s' % t] = dict(estimate=m, lo=m - 1.96 * se, hi=m + 1.96 * se)
    return out


def main(src, out, pub):
    A = pd.read_csv(src)
    R = {'devices': int(len(A))}
    # 1. size beyond the first cell
    R['size_model'] = size_model(A)
    R['size_minus_one_model'] = size_model(A, offset_one=True)
    # 2. single-cell activity spaces
    single = {}
    for g in (50, 75, 95):
        for t in ('enclave', 'mixed', 'native'):
            B = A[A.type == t]
            m, se = cluster_mean((B['s%d' % g] == 1).values.astype(float), B.home_tract.values)
            single['%s_%d' % (t, g)] = dict(share=m, lo=m - 1.96 * se, hi=m + 1.96 * se)
        x = A[A.type == 'enclave']; y = A[A.type == 'native']
        dd, se = cluster_diff((x['s%d' % g] == 1).values.astype(float), x.home_tract.values,
                              (y['s%d' % g] == 1).values.astype(float), y.home_tract.values)
        single['EN_%d' % g] = dict(diff=dd, lo=dd - 1.96 * se, hi=dd + 1.96 * se)
    single['all_50'] = float((A.s50 == 1).mean())
    R['single_cell'] = single
    # 3. devices whose core includes the home tract
    hb = pd.Series(A.home.values.astype(float), index=A.dev.values)
    nod_ids = set(A.home_tract.astype(str))
    hic = home_in_core(out, set(int(v) for v in A.dev), hb, nod_ids)
    A['home_in_core'] = A.dev.map(hic).fillna(False).astype(bool)
    R['home_in_core_share'] = {t: float(A.loc[A.type == t, 'home_in_core'].mean()) for t in ('enclave', 'mixed', 'native')}
    R['home_in_core_share']['all'] = float(A.home_in_core.mean())
    Sub = A[A.home_in_core]
    R['home_in_core_devices'] = int(len(Sub))
    R['type_differences_all'] = type_differences(A)
    R['type_differences_home_in_core'] = type_differences(Sub)
    R['size_model_home_in_core'] = size_model(Sub)
    json.dump(R, open(os.path.join(pub, 'activity_space_floor_cpt60.json'), 'w'), indent=1)
    print(json.dumps(R, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:4])
