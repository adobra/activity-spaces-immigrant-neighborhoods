"""review7_prep.py - inputs for the R scripts of review 7 that need device-level data (F3, F5, F6). Run where the
SafeGraph-derived files are (outside Dropbox); it writes only tract-level matrices, a per-device table of homes that
stays outside Dropbox, and the tract raster in a form that R reads.

  python3 review7_prep.py SG_DERIVED OUT_DIR
SG_DERIVED  ~/safegraph2_data/derived      (safegraph_pings/ and review5/ below it)
OUT_DIR     ~/safegraph2_data/derived/review7

Writes to OUT_DIR
  theta_397_corr.csv, theta_397_night.csv   relational strengths of the devices whose night-time tract is their estimated
                                            home (corr) and of the devices observed at night, with their night-time
                                            tract as home (night); the 397 populated tracts, as theta_397.csv (F3)
  devices_397_homes.csv                     devices per home tract in each version (F3)
  device_homes.csv.gz                       per device: estimated home tract, night-time tract, hours at night, and
                                            whether the two agree (F6; device level, keep outside Dropbox)
  theta_397_p0.csv ... theta_397_p3.csv     relational strengths by period from the shards (pn_combined.npz), for the
                                            check of the R port of the period computation (F5)
  kc_tract_raster.bin, kc_tract_raster.json the tract raster as little-endian 32-bit integers in row-major order, with its
                                            grid (F5)
  shard1_check.csv                          totals of the shard of ping file 1 by period, for the check of the R port
"""
import sys, os, glob, json
import numpy as np
import pandas as pd

SG, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
P = os.path.join(SG, 'safegraph_pings')
meta = json.load(open(os.path.join(P, 'kc_tract_raster.json')))
geo = meta['geoids']
ng = len(geo)
ref = pd.read_csv(os.path.join(SG, 'ame', 'theta_397.csv'), dtype={'home_tract10': str}, nrows=1)
ids = list(ref.columns[1:])                                # the 397 populated tracts, in the order of theta_397.csv
ix = np.array([geo.index(g) for g in ids])


def write_theta(M, path):
    M = M[np.ix_(ix, ix)]
    df = pd.DataFrame(M, index=pd.Index(ids, name='home_tract10'), columns=ids)
    df.to_csv(path, float_format='%.10g')


# ---- F3: relational strengths of the devices whose homes are checked against night-time tracts --------------------------
H = np.load(os.path.join(SG, 'review5', 'homes.npz'))
assert [str(g) for g in H['geoids']] == geo
write_theta(H['theta_corr'], os.path.join(OUT, 'theta_397_corr.csv'))
write_theta(H['theta_night'], os.path.join(OUT, 'theta_397_night.csv'))
pd.DataFrame({'tract10': ids, 'devices_all': H['devices_all'][ix], 'devices_corr': H['devices_corr'][ix],
              'devices_night': H['devices_night'][ix]}).to_csv(os.path.join(OUT, 'devices_397_homes.csv'), index=False)

# ---- F5: period matrices from the shards and the raster -----------------------------------------------------------------
C = np.load(os.path.join(P, 'pn_combined.npz'))
assert [str(g) for g in C['geoids']] == geo
for q in range(4):
    write_theta(C['theta_p%d' % q], os.path.join(OUT, 'theta_397_p%d.csv' % q))
ras = np.load(os.path.join(P, 'kc_tract_raster.npy')).astype('<i4')
ras.tofile(os.path.join(OUT, 'kc_tract_raster.bin'))
json.dump({'xmin': meta['xmin'], 'ymin': meta['ymin'], 'res': meta['res'], 'nrow': int(ras.shape[0]),
           'ncol': int(ras.shape[1]), 'geoids': geo}, open(os.path.join(OUT, 'kc_tract_raster.json'), 'w'))
z = np.load(os.path.join(P, 'pn_shards', '1.npz'))
kc = z['tract'].astype(np.int64) < 398
rows = [dict(period=q, seconds_kc=float(z['same_p'][kc, q].astype(np.float64).sum()),
             seconds_out=float(z['same_p'][~kc, q].astype(np.float64).sum())) for q in range(4)]
pd.DataFrame(rows).assign(pairs=int(z['dev'].size), devices=int(np.unique(z['dev']).size),
                          pings=int(z['n_pings'])).to_csv(os.path.join(OUT, 'shard1_check.csv'), index=False)

# ---- F6: night-time tract of every device used in the main estimates ---------------------------------------------------
dv = pd.read_csv(os.path.join(P, 'kc_devices.csv'), dtype={'home_tract': str})
dv = dv[dv.home_tract.isin(set(geo))]
home = pd.Series(pd.Categorical(dv.home_tract, categories=geo).codes, index=dv.UniqueIDs.astype(np.int64).values)
parts = []
for p in sorted(glob.glob(os.path.join(P, 'pn_shards', '*.npz')), key=lambda s: int(os.path.basename(s)[:-4])):
    z = np.load(p)
    dev, trc = z['dev'], z['tract'].astype(np.int64)
    sp = z['same_p'].astype(np.float64)
    k = trc < ng
    dev, trc, sp = dev[k], trc[k], sp[k]
    ud, inv = np.unique(dev, return_inverse=True)
    tot = np.bincount(inv, weights=sp.sum(1), minlength=ud.size)
    night = sp[:, 3]
    ntot = np.bincount(inv, weights=night, minlength=ud.size)
    o2 = np.lexsort((night, inv))
    si = inv[o2]
    last = np.r_[si[1:] != si[:-1], True]
    modal = np.full(ud.size, -1, np.int64)
    modal[si[last]] = trc[o2][last]
    h = home.reindex(ud).values
    known = ~np.isnan(h)
    h = np.where(known, h, -1).astype(np.int64)
    okd = known & (tot / 3600 >= 1)
    nok = okd & (ntot / 3600 >= 1) & (modal >= 0)
    sel = okd
    parts.append(pd.DataFrame({'dev': ud[sel], 'home_tract': np.array(geo)[h[sel]],
                               'night_tract': np.where(nok[sel], np.array(geo)[np.maximum(modal[sel], 0)], ''),
                               'hours': tot[sel] / 3600, 'night_hours': ntot[sel] / 3600,
                               'agree': (nok & (modal == h))[sel].astype(int)}))
D = pd.concat(parts, ignore_index=True)
D.to_csv(os.path.join(OUT, 'device_homes.csv.gz'), index=False, compression='gzip')
summ = {'devices': int(len(D)), 'night_devices': int((D.night_tract != '').sum()), 'agree': int(D.agree.sum()),
        'theta_corr_devices': float(H['devices_corr'][ix].sum()), 'theta_night_devices': float(H['devices_night'][ix].sum())}
json.dump(summ, open(os.path.join(OUT, 'prep_info.json'), 'w'), indent=1)
print(json.dumps(summ, indent=1))
