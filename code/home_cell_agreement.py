"""home_cell_agreement.py - how often the home activity space (the smallest set of 250 m cells holding half of a
device's gap-free time) reaches into the device's SafeGraph home tract. Aggregates only.

Run:  python3 home_cell_agreement.py OUTDIR TAU NODAL_CSV PUBDIR
  OUTDIR  output folder of cpt_from_pings.py (cpt_shards/, kc_devices.csv, kc_tract_raster.json)
Writes PUBDIR/home_cell_agreement_cpt<tau>.csv: by type of home tract, the share of devices whose home activity space
has gap-free time in the home tract, and the mean share of the time in the home activity space spent in the home tract.
Uses the devices of activity_spaces.py: at least one gap-free hour in the cells of populated tracts.
"""
import sys, os, glob, json
import numpy as np
import pandas as pd

TAU_GRID = [10, 15, 20, 30, 45, 60, 90, 120]
out, tau, nodal_csv, pub = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
q = TAU_GRID.index(tau)
nod = pd.read_csv(nodal_csv, dtype={'tract10': str}).set_index('tract10')
geo = json.load(open(os.path.join(out, 'kc_tract_raster.json')))['geoids']
ok_tract = np.array([g in nod.index for g in geo])
d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
d = d[d.home_tract.isin(set(geo))]
home = pd.Series(pd.Categorical(d.home_tract, categories=geo).codes.astype(np.int64), index=d.UniqueIDs.astype(np.int64).values)
rows = []
for p in sorted(glob.glob(os.path.join(out, 'cpt_shards', '*.npz'))):
    z = np.load(p)
    dev, cell, trc = z['g_dev'], z['g_cell'].astype(np.int64), z['g_tract'].astype(np.int64)
    sec = z['g_sec'][:, q].astype(np.float64)
    m = (sec > 0) & ok_tract[trc]
    dev, cell, trc, sec = dev[m], cell[m], trc[m], sec[m]
    h = home.reindex(dev).values
    inhome = sec * (trc == h)
    key = dev * 200_000 + cell
    uk, inv = np.unique(key, return_inverse=True)
    csec = np.bincount(inv, weights=sec); chome = np.bincount(inv, weights=inhome)
    cdev = uk // 200_000
    o = np.lexsort((-csec, cdev)); cdev, csec, chome = cdev[o], csec[o], chome[o]
    ud, start, cnt = np.unique(cdev, return_index=True, return_counts=True)
    for dv, s0, n in zip(ud, start, cnt):
        t = csec[s0:s0 + n]; hm = chome[s0:s0 + n]; tot = t.sum()
        if tot / 3600 < 1.0:
            continue
        k = int(np.searchsorted(np.cumsum(t) / tot, 0.5 - 1e-12)) + 1
        k = min(k, n)
        rows.append((int(dv), bool(hm[:k].sum() > 0), hm[:k].sum() / t[:k].sum(), hm.sum() / tot))
A = pd.DataFrame(rows, columns=['dev', 'as50_in_home', 'as50_home_share', 'home_share'])
A['type'] = nod.reindex([geo[i] for i in home.reindex(A.dev).values])['group'].values
A = A[A.type.notna()]
G = A.groupby('type')[['as50_in_home', 'as50_home_share', 'home_share']].mean()
G.loc['all'] = A[['as50_in_home', 'as50_home_share', 'home_share']].mean()
G['devices'] = A.groupby('type').size().reindex(G.index).fillna(len(A)).astype(int)
G.to_csv(os.path.join(pub, 'home_cell_agreement_cpt%d.csv' % tau))
print(G.round(3))
