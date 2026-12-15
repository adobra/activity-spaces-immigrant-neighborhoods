"""review5_prep.py - tract and tract-pair covariates for the review-5 analyses (public data only).

Writes, for the R scripts of review 5:
  tracts_review5.csv     one row per populated tract: type, population, foreign-born residents and share, income,
                         density, land area, transit service, jobs, income quartile, TIGER internal point, 2010 center
                         of population, Eastside flag, interior flag (no tract of another county within 5 km),
                         the share of non-Hispanic White residents, and the spatial clusters used by the bootstraps
                         (k-means on the coordinates with 20, 40 and 80 clusters, random_state 7, as in S2 Table Q)
  dyads_review5.csv.gz   one row per ordered pair of distinct tracts: distances between geographic centers and between
                         centers of population, Lake Washington crossing, Vashon ferry, commuters, racial and ethnic
                         dissimilarity, absolute differences in log income, log density and foreign-born share
Reads public data and the tract-level device counts and out-degrees; no Advan data are read.
"""
import sys, os, json, struct, zipfile
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from matplotlib.path import Path

# PROJECT_DIR: the project folder (Data/ with the public data, Analysis/ with ame/inputs and exposure); default: the
# working directory. Output folder: the first argument, or PROJECT_DIR/Analysis/sensitivity/review5/inputs, where
# the scripts of review5/ and review7/ read it.
U = os.environ.get('PROJECT_DIR', os.getcwd())
PROJ = U
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(U, 'Analysis', 'sensitivity', 'review5', 'inputs')
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # code/ (tract_points.py)
from tract_points import tiger_points                                     # noqa: E402

nod = pd.read_csv(U + '/Analysis/ame/inputs/nodal_covariates.csv', dtype={'tract10': str})
ex = pd.read_csv(U + '/Analysis/exposure/tract_exposure_measures.csv', dtype={'tract10': str}).set_index('tract10')
ids = list(nod.tract10)
n = len(ids)
nod = nod.set_index('tract10')
ex = ex.loc[ids]
typ = nod.group.map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values

pts = tiger_points(PROJ + '/Data/tiger/tl_2019_53_tract.zip').loc[ids]
xy = np.column_stack([pts.lon.values * np.cos(np.radians(47.5)), pts.lat.values])
clusters = {K: KMeans(n_clusters=K, n_init=20, random_state=7).fit_predict(xy) for K in (20, 40, 80)}
east = (pts.lon.values > -122.23) & (pts.lat.values > 47.50)

cp = pd.read_csv(U + '/Data/cenpop/CenPop2010_Mean_TR.txt', dtype=str)
cp = cp[cp.STATEFP == '53']
cp['GEOID'] = cp.STATEFP + cp.COUNTYFP + cp.TRACTCE
cp = cp.set_index('GEOID').loc[ids]
plat, plon = cp.LATITUDE.astype(float).values, cp.LONGITUDE.astype(float).values


def hav(la1, lo1, la2, lo2):
    p = np.pi / 180
    a = np.sin((la2 - la1) * p / 2) ** 2 + np.cos(la1 * p) * np.cos(la2 * p) * np.sin((lo2 - lo1) * p / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(a))


# tracts within 5 km of a tract of another county (TIGER internal points of all Washington tracts)
zt = zipfile.ZipFile(PROJ + '/Data/tiger/tl_2019_53_tract.zip')
nm = {x.rsplit('.', 1)[-1].lower(): x for x in zt.namelist()}
db = zt.read(nm['dbf'])
nrec, hlen, rlen = struct.unpack('<IHH', db[4:12])
fl, off = [], 32
while db[off] != 0x0D:
    dd = db[off:off + 32]; fl.append((dd[:11].split(b'\0')[0].decode(), dd[16])); off += 32
oth = []
for i in range(nrec):
    r = db[hlen + i * rlen: hlen + (i + 1) * rlen]
    p, rec = 1, {}
    for name, ln in fl:
        rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
    if rec['COUNTYFP'] != '033':
        oth.append((float(rec['INTPTLAT']), float(rec['INTPTLON'])))
oth = np.array(oth)
dmin = np.array([hav(la, lo, oth[:, 0], oth[:, 1]).min() for la, lo in zip(plat, plon)])
interior = dmin >= 5.0

r3 = pd.read_csv(U + '/Data/acs/B03002_acs5_2019_tracts_53033.csv', dtype={'GEOID': str}).set_index('GEOID').loc[ids]
tot3 = r3.B03002_001E.values.astype(float)
grp = np.column_stack([r3.B03002_003E, r3.B03002_004E, r3.B03002_006E, r3.B03002_012E]).astype(float)
S3 = np.column_stack([grp, tot3 - grp.sum(1)]) / tot3[:, None]

T = pd.DataFrame({'tract10': ids, 'type': typ, 'pop': ex['pop'].values, 'fb': ex.fb.values, 'pi': ex.pi.values,
                  'mhi': nod.mhi.values, 'density': nod.density.values, 'land_km2': nod.land_km2.values,
                  'transit_freq': nod.transit_freq.values, 'jobs': nod.jobs_kc_residents.values,
                  'out_degree': nod.out_degree.values, 'devices': ex.devices.values, 'income_q': ex.income_q.values,
                  'lon': pts.lon.values, 'lat': pts.lat.values, 'pc_lon': plon, 'pc_lat': plat,
                  'eastside': east.astype(int), 'interior': interior.astype(int), 'nhw_share': S3[:, 0],
                  'k20': clusters[20], 'k40': clusters[40], 'k80': clusters[80]})

dy = pd.read_csv(U + '/Analysis/ame/inputs/dyadic_covariates.csv.gz', dtype={'home_tract10': str, 'dest_tract10': str})
pos = {g: i for i, g in enumerate(ids)}
o = dy.home_tract10.map(pos).values.astype(int)
d = dy.dest_tract10.map(pos).values.astype(int)
assert len(dy) == n * (n - 1) and (o != d).all()
dist_pc = np.maximum(hav(plat[o], plon[o], plat[d], plon[d]), 0.1)

# Lake Washington crossing between centers of population (as in S2 Table R)
zf = PROJ + '/Data/tl_2019_53033_areawater/tl_2019_53033_areawater'
dbf = open(zf + '.dbf', 'rb').read(); shp = open(zf + '.shp', 'rb').read()
nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12])
flds, off = [], 32
while dbf[off] != 0x0D:
    dd = dbf[off:off + 32]; flds.append((dd[:11].split(b'\0')[0].decode(), dd[16])); off += 32
recs = []
for i in range(nrec):
    r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]
    p, rec = 1, {}
    for name, ln in flds:
        rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
    recs.append(rec)
best, off, i = None, 100, 0
while off < len(shp):
    _, clen = struct.unpack('>ii', shp[off:off + 8])
    c = shp[off + 8: off + 8 + clen * 2]; off += 8 + clen * 2
    rec = recs[i]; i += 1
    if struct.unpack('<i', c[:4])[0] == 0:
        continue
    nmw = rec.get('FULLNAME', '')
    if ('Washington' in nmw and nmw.startswith('Lk Washington')) or nmw == 'Lake Washington':
        npart, npt = struct.unpack('<ii', c[36:44])
        parts = list(struct.unpack('<%di' % npart, c[44:44 + 4 * npart])) + [npt]
        pp = np.frombuffer(c[44 + 4 * npart: 44 + 4 * npart + 16 * npt], dtype='<f8').reshape(-1, 2)
        ring = max((pp[a:b] for a, b in zip(parts[:-1], parts[1:])), key=len)
        if best is None or len(ring) > len(best):
            best = ring
lake_path = Path(best[::3])
cross = np.zeros(len(o), bool)
lx0, ly0 = best.min(0); lx1, ly1 = best.max(0)
cand = np.nonzero((np.minimum(plon[o], plon[d]) < lx1) & (np.maximum(plon[o], plon[d]) > lx0) &
                  (np.minimum(plat[o], plat[d]) < ly1) & (np.maximum(plat[o], plat[d]) > ly0))[0]
for k in cand:
    seg = Path(np.array([[plon[o[k]], plat[o[k]]], [plon[d[k]], plat[d[k]]]]))
    cross[k] = lake_path.intersects_path(seg, filled=False)
vashon = (plon < -122.40) & (plat < 47.52) & (plat > 47.30)
ferry = vashon[o] != vashon[d]

lmhi, ldens = np.log(nod.mhi.values), np.log(nod.density.values)
pi = ex.pi.values
Dy = pd.DataFrame({'home_tract10': dy.home_tract10.values, 'dest_tract10': dy.dest_tract10.values,
                   'dist_km': dy.dist_km.values, 'dist_pc_km': np.round(dist_pc, 4), 'lake': cross.astype(int),
                   'ferry': ferry.astype(int), 'commuters': dy.commuters.values,
                   'race_diss': np.round(0.5 * np.abs(S3[o] - S3[d]).sum(1), 6),
                   'dinc': np.round(np.abs(lmhi[o] - lmhi[d]), 6), 'ddens': np.round(np.abs(ldens[o] - ldens[d]), 6),
                   'dpi': np.round(np.abs(pi[o] - pi[d]), 6)})
os.makedirs(OUT, exist_ok=True)
T.to_csv(os.path.join(OUT, 'tracts_review5.csv'), index=False)
Dy.to_csv(os.path.join(OUT, 'dyads_review5.csv.gz'), index=False, compression='gzip')
info = {'tracts': n, 'pairs': len(Dy), 'eastside_enclave': int(((typ == 'E') & east).sum()),
        'interior_tracts': int(interior.sum()), 'pairs_crossing_lake': int(cross.sum()), 'pairs_ferry': int(ferry.sum()),
        'median_shift_km': float(np.median(np.abs(dist_pc - dy.dist_km.values))),
        'cluster_sizes_k40': np.bincount(clusters[40]).tolist()}
json.dump(info, open(os.path.join(OUT, 'prep_info.json'), 'w'), indent=1)
print(json.dumps(info))
