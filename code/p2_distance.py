"""p2_distance.py - checks on how distance is measured.

Variants of the gravity benchmark and of the PPML association (S2 Table A, (b)):
  centers   distances between the 2010 Census tract centers of population instead of the geographic centers
  barriers  as centers, plus indicators for pairs whose straight line crosses Lake Washington and for pairs with one
            tract on Vashon Island (reached by ferry), as pair covariates
  interior  as barriers, with the tracts within 5 km of a tract outside King County left out as origins of the
            measures (their residents may spend uncounted time across the county line)
Reported: county gap away from home, the benchmark gap, the excess, the departures of trips out by type, psi_EN.
"""
import json
import zipfile
import struct

import numpy as np
import pandas as pd
from matplotlib.path import Path

from p2_common import U, PROJ, OUT, load, county_gap, ipf, ppml_fe, ns_basis

S = load()
n, o, d, typ, pi, pop, fb, ids, Th = S['n'], S['o'], S['d'], S['typ'], S['pi'], S['pop'], S['fb'], S['ids'], S['Th']
G = {k: typ == k for k in 'EMN'}
z = lambda v: (v - v.mean()) / v.std(ddof=1)
cp = pd.read_csv(U + '/Data/cenpop/CenPop2010_Mean_TR.txt', dtype=str)
cp = cp[(cp.STATEFP == '53')]
cp['GEOID'] = cp.STATEFP + cp.COUNTYFP + cp.TRACTCE
cp = cp.set_index('GEOID')
lat = cp.loc[ids, 'LATITUDE'].astype(float).values
lon = cp.loc[ids, 'LONGITUDE'].astype(float).values


def hav(la1, lo1, la2, lo2):
    p = np.pi / 180
    a = np.sin((la2 - la1) * p / 2) ** 2 + np.cos(la1 * p) * np.cos(la2 * p) * np.sin((lo2 - lo1) * p / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(a))


dist_pc = np.maximum(hav(lat[o], lon[o], lat[d], lon[d]), 0.1)
dist_gc = S['D'][o, d]
# Lake Washington: the largest water polygon of the county
zf = PROJ + '/Data/tl_2019_53033_areawater/tl_2019_53033_areawater'
import sys                                               # noqa: E402
dbf = open(zf + '.dbf', 'rb').read()
shp = open(zf + '.shp', 'rb').read()
nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12])
flds, off = [], 32
while dbf[off] != 0x0D:
    dd = dbf[off:off + 32]
    flds.append((dd[:11].split(b'\0')[0].decode(), dd[16]))
    off += 32
recs = []
for i in range(nrec):
    r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]
    p, rec = 1, {}
    for name, ln in flds:
        rec[name] = r[p:p + ln].decode('latin-1').strip()
        p += ln
    recs.append(rec)
best, off, i = None, 100, 0
while off < len(shp):
    _, clen = struct.unpack('>ii', shp[off:off + 8])
    c = shp[off + 8: off + 8 + clen * 2]
    off += 8 + clen * 2
    rec = recs[i]
    i += 1
    if struct.unpack('<i', c[:4])[0] == 0:
        continue
    if 'Washington' in rec.get('FULLNAME', '') and rec.get('FULLNAME', '').startswith('Lk Washington') or rec.get('FULLNAME', '') == 'Lake Washington':
        npart, npt = struct.unpack('<ii', c[36:44])
        parts = list(struct.unpack('<%di' % npart, c[44:44 + 4 * npart])) + [npt]
        pts = np.frombuffer(c[44 + 4 * npart: 44 + 4 * npart + 16 * npt], dtype='<f8').reshape(-1, 2)
        ring = max((pts[a:b] for a, b in zip(parts[:-1], parts[1:])), key=len)
        if best is None or len(ring) > len(best):
            best = ring
assert best is not None, 'Lake Washington not found'
lake = Path(best[::3])
cross = np.zeros(len(o), bool)
# only pairs whose bounding box overlaps the lake can cross it
lx0, ly0 = best.min(0)
lx1, ly1 = best.max(0)
cand = np.nonzero((np.minimum(lon[o], lon[d]) < lx1) & (np.maximum(lon[o], lon[d]) > lx0) &
                  (np.minimum(lat[o], lat[d]) < ly1) & (np.maximum(lat[o], lat[d]) > ly0))[0]
for k in cand:
    seg = Path(np.array([[lon[o[k]], lat[o[k]]], [lon[d[k]], lat[d[k]]]]))
    cross[k] = lake.intersects_path(seg, filled=False)
vashon = (lon < -122.40) & (lat < 47.52) & (lat > 47.30)
ferry = (vashon[o] != vashon[d]).astype(float)
# tracts within 5 km of a tract outside King County (TIGER internal points of all Washington tracts)
zt = zipfile.ZipFile(PROJ + '/Data/tiger/tl_2019_53_tract.zip')
nm = {x.rsplit('.', 1)[-1].lower(): x for x in zt.namelist()}
db = zt.read(nm['dbf'])
nrec, hlen, rlen = struct.unpack('<IHH', db[4:12])
fl, off = [], 32
while db[off] != 0x0D:
    dd = db[off:off + 32]
    fl.append((dd[:11].split(b'\0')[0].decode(), dd[16]))
    off += 32
oth = []
for i in range(nrec):
    r = db[hlen + i * rlen: hlen + (i + 1) * rlen]
    p, rec = 1, {}
    for name, ln in fl:
        rec[name] = r[p:p + ln].decode('latin-1').strip()
        p += ln
    if rec['COUNTYFP'] != '033':
        oth.append((float(rec['INTPTLAT']), float(rec['INTPTLON'])))
oth = np.array(oth)
dmin = np.array([hav(la, lo, oth[:, 0], oth[:, 1]).min() for la, lo in zip(lat, lon)])
edge = dmin < 5.0

Xjobs = [z(np.log(pop)[d]), z(np.log1p(S['nod'].jobs_kc_residents.values.astype(float))[d])]
inter = np.column_stack([((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')])
y = Th[o, d]
R = np.bincount(o, weights=y, minlength=n)
Cm = np.bincount(d, weights=y, minlength=n)
away = np.bincount(o, weights=y * pi[d], minlength=n) / R
s = y / R[o]
res = {'pairs_crossing_lake': int(cross.sum()), 'pairs_ferry': int(ferry.sum()), 'edge_tracts': int(edge.sum()),
       'edge_by_type': {k: int((edge & G[k]).sum()) for k in 'EMN'},
       'median_shift_km': float(np.median(np.abs(dist_pc - dist_gc)))}
for lab, dist, extra, keep in (('geographic centers (main)', dist_gc, [], None),
                               ('population centers', dist_pc, [], None),
                               ('population centers, lake and ferry', dist_pc, [cross.astype(float), ferry], None),
                               ('population centers, lake and ferry, interior origins', dist_pc,
                                [cross.astype(float), ferry], ~edge)):
    Bd, _ = ns_basis(np.log(dist), 4)
    Xg = np.column_stack([Bd] + Xjobs + extra)
    beta, mu, *_ = ppml_fe(s, Xg, [(o, n)])
    q = mu / np.bincount(o, weights=mu, minlength=n)[o]
    grav = np.bincount(o, weights=q * pi[d], minlength=n)
    bt, *_ = ppml_fe(y, np.column_stack([inter, Bd] + extra), [(o, n), (d, n)])
    Wc = ipf(np.exp(np.column_stack([Bd] + extra) @ bt[4:]), R, Cm, o, d, n)
    cf = np.bincount(o, weights=Wc * pi[d], minlength=n) / np.bincount(o, weights=Wc, minlength=n)
    m = np.ones(n, bool) if keep is None else keep
    r = {'gap': county_gap(away[m], fb[m], pop[m]), 'gap_grav': county_gap(grav[m], fb[m], pop[m]),
         'gap_cf': county_gap(cf[m], fb[m], pop[m]), 'psi_EN': float(bt[0])}
    if extra:
        r['coef_lake'] = float(beta[-2])
        r['coef_ferry'] = float(beta[-1])
    r['excess_grav'] = r['gap'] - r['gap_grav']
    r['excess_cf'] = r['gap'] - r['gap_cf']
    for k in 'EN':
        r['dep_grav_' + k] = 100 * (away - grav)[m & G[k]].mean()
        r['dep_cf_' + k] = 100 * (away - cf)[m & G[k]].mean()
    res[lab] = r
    print(lab, {a: round(b, 3) for a, b in r.items()}, flush=True)
print({k: v for k, v in res.items() if not isinstance(v, dict) or k == 'edge_by_type'})
json.dump(res, open(OUT + '/out_distance.json', 'w'), indent=1, default=float)
