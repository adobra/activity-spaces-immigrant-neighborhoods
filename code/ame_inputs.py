"""ame_inputs.py

Inputs for the AME network regressions (ame_models.R), built from the rebuilt activity-space matrix and public data.

Run:  python3 ame_inputs.py DATA_DIR THETA_NPZ EXPOSURE_CSV OUT_PUBLIC OUT_PRIVATE
  DATA_DIR      the project's Data folder (ACS, TIGER, LODES, EPA Smart Location Database)
  THETA_NPZ     theta_kc_tract2010.npz from theta_from_pings.py
  EXPOSURE_CSV  Analysis/exposure/tract_exposure_measures.csv (the 397 populated tracts and their type)
  OUT_PUBLIC    folder for covariates from public data (Analysis/ame/inputs, in Dropbox)
  OUT_PRIVATE   folder outside Dropbox for the SafeGraph-derived outcome matrix

Outputs
  OUT_PRIVATE/theta_397.csv            397 x 397 matrix: row j, column k = theta_jk (share of the time of tract j's
                                       residents spent in tract k), first column = home tract
  OUT_PUBLIC/nodal_covariates.csv      one row per tract (type, population, land area, density, income, transit, jobs,
                                       out- and in-degree)
  OUT_PUBLIC/dyadic_covariates.csv.gz  one row per ordered pair of distinct tracts: distance and LODES commuters
  OUT_PUBLIC/table1_by_type.csv        Table 1 rebuilt from these inputs (means by tract type)

Definitions
  land area      TIGER 2019 ALAND, km2;  density = ACS 2015-19 population (B01003) / land area
  income         ACS 2015-19 median household income (B19013)
  transit        EPA Smart Location Database v3 D4C: aggregate frequency of transit service (trips per hour, weekday
                 4-7 pm) on routes stopping within 0.25 mile of a block group (GTFS of early 2020); a tract's value is
                 the land-area-weighted mean over its block groups, with no service (-99999) counted as 0
  distance       great-circle km between TIGER 2019 internal points
  commuters      LODES 2018 (JT00, all jobs) workers living in tract j and working in tract k
  jobs           LODES 2018 workers living in King County and working in the tract
  degrees        out-degree = sum_{k != j} theta_jk; in-degree = sum_{j != k} theta_jk (over the 397 tracts)
"""
import sys, os, zipfile, struct
import numpy as np
import pandas as pd

DATA, THETA, EXPO, OUT_PUB, OUT_PRIV = sys.argv[1:6]
os.makedirs(OUT_PUB, exist_ok=True); os.makedirs(OUT_PRIV, exist_ok=True)


def tiger(zpath):
    z = zipfile.ZipFile(zpath); nm = {n.rsplit('.', 1)[-1].lower(): n for n in z.namelist()}; dbf = z.read(nm['dbf'])
    nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12]); flds = []; off = 32
    while dbf[off] != 0x0D:
        d = dbf[off:off + 32]; flds.append((d[:11].split(b'\0')[0].decode(), d[16])); off += 32
    rows = []
    for i in range(nrec):
        r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]; p = 1; rec = {}
        for name, ln in flds:
            rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
        rows.append((rec['GEOID'], float(rec['ALAND']), float(rec['INTPTLAT']), float(rec['INTPTLON'])))
    return pd.DataFrame(rows, columns=['tract10', 'aland', 'lat', 'lon']).set_index('tract10')


def acs(table, col):
    d = pd.read_csv(os.path.join(DATA, 'acs', f'{table}_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str})
    return d.set_index('GEOID')[col]


# ---- tracts and outcome ---------------------------------------------------------------------------------------------
ex = pd.read_csv(EXPO, dtype={'tract10': str}).set_index('tract10')
ids = list(ex.index)
n = len(ids)
z = np.load(THETA)
geo = list(z['geoids'])
pos = [geo.index(g) for g in ids]
theta = z['theta'][np.ix_(pos, pos)]
pd.DataFrame(theta, index=pd.Index(ids, name='home_tract10'), columns=ids).to_csv(os.path.join(OUT_PRIV, 'theta_397.csv'))
off = ~np.eye(n, dtype=bool)

# ---- nodal covariates -----------------------------------------------------------------------------------------------
tg = tiger(os.path.join(DATA, 'tiger', 'tl_2019_53_tract.zip')).loc[ids]
nod = pd.DataFrame(index=pd.Index(ids, name='tract10'))
nod['group'] = ex.group
nod['pop'] = acs('B01003', 'B01003_001E').reindex(ids).values
nod['fb_share'] = ex.pi
nod['land_km2'] = tg.aland.values / 1e6
nod['density'] = nod['pop'] / nod.land_km2
nod['mhi'] = acs('B19013', 'B19013_001E').reindex(ids).values

sld = pd.read_csv(os.path.join(DATA, 'epa_sld', 'EPA_SmartLocationDatabase_V3_Jan_2021_Final.csv'),
                  usecols=['STATEFP', 'COUNTYFP', 'TRACTCE', 'BLKGRPCE', 'Ac_Land', 'D4C'],
                  dtype={'TRACTCE': str, 'BLKGRPCE': str})
sld = sld[(sld.STATEFP == 53) & (sld.COUNTYFP == 33)].copy()
sld['tract10'] = '53033' + sld.TRACTCE.str.zfill(6)
sld['freq'] = sld.D4C.where(sld.D4C >= 0, 0.0)
sld['w'] = sld.Ac_Land.clip(lower=0)
tr = sld.groupby('tract10').apply(lambda d: np.average(d.freq, weights=d.w) if d.w.sum() > 0 else d.freq.mean())
nod['transit_freq'] = tr.reindex(ids).values

od = pd.read_csv(os.path.join(DATA, 'lodes', 'wa_od_main_JT00_2018.csv.gz'), usecols=['w_geocode', 'h_geocode', 'S000'],
                 dtype={'w_geocode': str, 'h_geocode': str})
od = od[od.w_geocode.str.startswith('53033') & od.h_geocode.str.startswith('53033')]
od['h'] = od.h_geocode.str[:11]; od['w'] = od.w_geocode.str[:11]
flows = od.groupby(['h', 'w']).S000.sum()
nod['jobs_kc_residents'] = od.groupby('w').S000.sum().reindex(ids).fillna(0).values
nod['out_degree'] = (theta * off).sum(1)
nod['in_degree'] = (theta * off).sum(0)
nod.round(6).to_csv(os.path.join(OUT_PUB, 'nodal_covariates.csv'))

# ---- dyadic covariates ----------------------------------------------------------------------------------------------
lat, lon = np.radians(tg.lat.values), np.radians(tg.lon.values)
dist = 2 * 6371 * np.arcsin(np.sqrt(np.sin((lat[:, None] - lat[None, :]) / 2) ** 2
                                    + np.cos(lat[:, None]) * np.cos(lat[None, :]) * np.sin((lon[:, None] - lon[None, :]) / 2) ** 2))
ix = {g: i for i, g in enumerate(ids)}
C = np.zeros((n, n))
f = flows.reset_index()
f = f[f.h.isin(ix) & f.w.isin(ix)]
C[f.h.map(ix).values, f.w.map(ix).values] = f.S000.values
jj, kk = np.nonzero(off)
dy = pd.DataFrame({'home_tract10': np.array(ids)[jj], 'dest_tract10': np.array(ids)[kk],
                   'dist_km': np.round(dist[jj, kk], 4), 'commuters': C[jj, kk].astype(int)})
dy.to_csv(os.path.join(OUT_PUB, 'dyadic_covariates.csv.gz'), index=False)

# ---- Table 1 from these inputs --------------------------------------------------------------------------------------
t1 = nod.groupby('group').agg(neighborhoods=('pop', 'size'), fb_share=('fb_share', 'mean'), out_degree=('out_degree', 'mean'),
                             in_degree=('in_degree', 'mean'), density=('density', 'mean'), mhi=('mhi', 'mean'),
                             transit_freq=('transit_freq', 'mean'), jobs=('jobs_kc_residents', 'mean'))
t1 = t1.loc[['enclave', 'mixed', 'native']]
t1.round(4).to_csv(os.path.join(OUT_PUB, 'table1_by_type.csv'))
print(t1.round(3).T.to_string())
print('pairs %d; pairs with theta = 0: %d; with theta < 1e-5: %d; pairs with commuters > 0: %d'
      % (off.sum(), int((theta[off] == 0).sum()), int((theta[off] < 1e-5).sum()), int((C[off] > 0).sum())))
print('missing: income %d, transit %d' % (int(nod.mhi.isna().sum()), int(nod.transit_freq.isna().sum())))
