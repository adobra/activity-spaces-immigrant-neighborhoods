"""exposure_measures.py

Mobility-based exposure and isolation for King County tracts, adapted from Zhang and Cheng (2025, Demography
62:1237-1265), using the manuscript's time-based activity-space matrix theta (from theta_from_pings.py).

Measures for each 2010 tract j (pi_k = foreign-born share of tract k, ACS 2015-19):
  residential      pi_j
  distance-based   sum_k pop_k phi(d_jk) pi_k / sum_k pop_k phi(d_jk), phi = 1/distance, k != j
                   (Zhang and Cheng's distance benchmark; tract internal points from TIGER 2019)
  activity space   sum_k theta_jk pi_k, the foreign-born share of the places residents spend time, home included
  away from home   the same over k != j, rescaled to sum to one (comparable with the distance-based measure)
Decomposition (Zhang and Cheng's within / outward / inward split): with w_jk = pop_j * theta_jk, the time of
  tract j's residents in tract k scaled to the resident population (this also corrects for differences in
  device coverage between tracts),
    exposure_j = [w_jj pi_j + sum_{k!=j} w_jk pi_k + sum_{k!=j} w_kj pi_k] / [w_jj + sum_{k!=j} w_jk + sum_{k!=j} w_kj]
  and the three parts are the three terms of the numerator over the same denominator. (Zhang and Cheng's
  printed Eq. 10 also puts pi in the denominator, which would make the parts sum to one; and they weight by
  population density. Neither is used here.)
County-wide: native-born residents' exposure to the foreign-born and foreign-born residents' isolation are
  population-weighted means of the tract measures (their Eqs. 8-9); the normalised isolation index
  (P*_xx - P_x) / (1 - P_x) puts residential, distance-based and activity-space segregation on one scale.
  The same is done for the largest countries of birth (ACS B05006): residents born in a country and their
  exposure to others born there.
Also: the share of residents' time away from home spent in enclave, mixed and native tracts, by the type of the home
  tract, with the same shares under the distance-only weights (table_time_away_by_destination_type.csv).
Assumptions, as in Zhang and Cheng: residents of a tract move like the tract's average resident (non-selective
  mobility), and the people met in a tract mirror its residents (non-selective exposure).

Run: python3 exposure_measures.py DATA_DIR THETA_NPZ NP_OD_CSV OUT_DIR
  NP_OD_CSV  Neighborhood Patterns Plus flows by home and destination tract (licensed; prepare_dewey_data.R),
             or none to skip the comparison with that source
"""
import sys, os, json, zipfile, struct
import numpy as np
import pandas as pd

DATA, THETA, NPOD, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)


def acs(table):
    return pd.read_csv(os.path.join(DATA, 'acs', f'{table}_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str}).set_index('GEOID')


def tiger_points(zpath):
    z = zipfile.ZipFile(zpath); nm = {n.rsplit('.', 1)[-1].lower(): n for n in z.namelist()}; dbf = z.read(nm['dbf'])
    nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12]); fields = []; off = 32
    while dbf[off] != 0x0D:
        d = dbf[off:off + 32]; fields.append((d[:11].split(b'\0')[0].decode(), d[16])); off += 32
    rows = []
    for i in range(nrec):
        r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]; p = 1; rec = {}
        for name, ln in fields:
            rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
        rows.append((rec['GEOID'], float(rec['INTPTLAT']), float(rec['INTPTLON'])))
    return pd.DataFrame(rows, columns=['GEOID', 'lat', 'lon']).set_index('GEOID')


# ---- inputs ------------------------------------------------------------------------------------------------
z = np.load(THETA)
geo = list(z['geoids']); theta_all = z['theta']; ndev = z['devices']
b2, b1, b19, b6 = acs('B05002'), acs('B01003'), acs('B19013'), acs('B05006')
t = pd.DataFrame({'pop': b2.B05002_001E, 'fb': b2.B05002_013E, 'mhi': b19.B19013_001E})
t = t[t['pop'] > 0]
t['pi'] = t.fb / t['pop']
q1, q3 = np.quantile(t.pi, [0.25, 0.75])                          # the paper's Table 1 rule
t['group'] = np.where(t.pi > q3, 'enclave', np.where(t.pi <= q1, 'native', 'mixed'))
t['income_q'] = pd.qcut(t.mhi, 4, labels=['Q1', 'Q2', 'Q3', 'Q4'])
ids = [g for g in geo if g in t.index]                            # 397 populated tracts
pos = [geo.index(g) for g in ids]
theta = theta_all[np.ix_(pos, pos)]
t = t.loc[ids]
t['devices'] = ndev[pos]
n = len(ids); pi = t.pi.values; pop = t['pop'].values
off = ~np.eye(n, dtype=bool)
row = theta.sum(1)
theta_n = theta / row[:, None]                                    # time inside the county's populated tracts sums to one

# ---- tract measures ------------------------------------------------------------------------------------------
pts = tiger_points(os.path.join(DATA, 'tiger', 'tl_2019_53_tract.zip')).loc[ids]
lat, lon = np.radians(pts.lat.values), np.radians(pts.lon.values)
dist = 2 * 6371 * np.arcsin(np.sqrt(np.sin((lat[:, None] - lat[None, :]) / 2) ** 2
                                    + np.cos(lat[:, None]) * np.cos(lat[None, :]) * np.sin((lon[:, None] - lon[None, :]) / 2) ** 2))
phi = np.where(off, pop[None, :] / np.maximum(dist, 0.1), 0)
t['res'] = pi
t['dist'] = (phi @ pi) / phi.sum(1)
t['act'] = theta_n @ pi
away = theta_n * off
t['away'] = (away @ pi) / away.sum(1)
t['home_time'] = np.diag(theta_n)
w = pop[:, None] * theta_n                                         # resident-population-scaled time flows
within = np.diag(w) * pi
outw = (w * off) @ pi
inw = (w * off).T @ pi
den = np.diag(w) + (w * off).sum(1) + (w * off).sum(0)
t['dec_within'], t['dec_out'], t['dec_in'] = within / den, outw / den, inw / den
t['dec_total'] = t.dec_within + t.dec_out + t.dec_in
t['comp_out'] = outw / (w * off).sum(1)                           # foreign-born share where residents go
t['comp_in'] = inw / (w * off).sum(0)                             # foreign-born share where visitors live
t['time_out_share'] = (w * off).sum(1) / den
t['time_in_share'] = (w * off).sum(0) / den

# ---- where residents spend their time away from home, by tract type, and the distance-only benchmark --------------
G = ['enclave', 'mixed', 'native']; gv = t.group.values
away_n = away / away.sum(1, keepdims=True); phi_n = phi / phi.sum(1, keepdims=True)
type_shares = {name: {a: {b: round(float(M[gv == a][:, gv == b].sum(1).mean()), 4) for b in G} for a in G}
               for name, M in (('time_away_from_home', away_n), ('distance_only', phi_n))}
pd.DataFrame([{'measure': name, 'origin_type': a, **type_shares[name][a]} for name in type_shares for a in G]).to_csv(
    os.path.join(OUT, 'table_time_away_by_destination_type.csv'), index=False)

# ---- county-wide exposure and isolation -----------------------------------------------------------------------
nat = t['pop'] - t.fb
P = t.fb.sum() / t['pop'].sum()
county = {}
for k in ('res', 'dist', 'act', 'away', 'dec_total'):
    iso = float((t.fb * t[k]).sum() / t.fb.sum()); exp_ = float((nat * t[k]).sum() / nat.sum())
    county[k] = {'foreign_born_isolation': round(iso, 4), 'native_exposure_to_foreign_born': round(exp_, 4),
                 'gap': round(iso - exp_, 4), 'normalised_isolation': round((iso - P) / (1 - P), 4)}

# ---- countries of birth: co-national isolation in residence and in activity space ----------------------------
lab = pd.read_csv(os.path.join(DATA, 'acs', 'B05006_acs5_2019_tracts_53033_labels.csv'))
leaf = {v: l.split('!!')[-1].rstrip(':') for v, l in zip(lab.variable, lab.label) if v.endswith('E')}
skip = ('Other', 'n.e.c', 'Europe', 'Asia', 'Africa', 'America', 'Caribbean', 'Oceania', 'China', 'United Kingdom, excl', 'England', 'Scotland', 'Azores')
cand = {v: name for v, name in leaf.items() if v != 'B05006_001E' and not any(name.startswith(s) or s in name for s in skip)}
cand['B05006_050E'] = 'China (excl. Hong Kong and Taiwan)'
born = b6.loc[ids, list(cand)].fillna(0)
top = born.sum().sort_values(ascending=False).head(15)
origins = {}
for v in top.index:
    nc = born[v].values; pc = nc / pop
    if nc.sum() <= 0:
        continue
    res_iso = float((nc * pc).sum() / nc.sum()); act_iso = float((nc * (theta_n @ pc)).sum() / nc.sum())
    away_iso = float((nc * ((away @ pc) / away.sum(1))).sum() / nc.sum()); dist_iso = float((nc * ((phi @ pc) / phi.sum(1))).sum() / nc.sum())
    share = nc.sum() / pop.sum()
    origins[cand[v]] = {'residents': int(nc.sum()), 'county_share': round(share, 4),
                        'isolation_residence': round(res_iso, 4), 'isolation_distance': round(dist_iso, 4),
                        'isolation_activity_space': round(act_iso, 4), 'isolation_away_from_home': round(away_iso, 4),
                        'times_county_share_residence': round(res_iso / share, 2), 'times_county_share_activity': round(act_iso / share, 2)}

# ---- comparison with the 2019 Neighborhood Patterns flows ------------------------------------------------------
if NPOD.lower() != 'none':
    od = pd.read_csv(NPOD, dtype={'home_tract10': str, 'dest_tract10': str})
    od = od[od.home_tract10.isin(ids) & od.dest_tract10.isin(ids)]
    ix = {g: i for i, g in enumerate(ids)}
    V = np.zeros((n, n)); V[od.home_tract10.map(ix), od.dest_tract10.map(ix)] = od.visitors
    with np.errstate(invalid='ignore', divide='ignore'):
        Vs = (V * off) / (V * off).sum(1, keepdims=True)
    As = away / away.sum(1, keepdims=True)
    t['np_away'] = (Vs @ pi)
    ok = off & np.isfinite(As) & np.isfinite(Vs)
    cmp_ = {'corr_pair_shares_away_from_home': round(float(np.corrcoef(As[ok], Vs[ok])[0, 1]), 3),
            'corr_pair_shares_log': round(float(np.corrcoef(np.log(As[ok] + 1e-5), np.log(Vs[ok] + 1e-5))[0, 1]), 3),
            'corr_tract_away_exposure': round(float(t.away.corr(t.np_away)), 3)}
else:
    t['np_away'] = np.nan
    cmp_ = {}

# ---- summaries by tract type and by type x income ----------------------------------------------------------------
cols = ['res', 'dist', 'act', 'away', 'home_time', 'dec_within', 'dec_out', 'dec_in', 'dec_total', 'comp_out', 'comp_in',
        'time_out_share', 'time_in_share']
by_group = t.groupby('group')[cols].mean().round(4).loc[['enclave', 'mixed', 'native']]
spread = t.groupby('group')['act'].describe()[['std', '25%', '50%', '75%']].round(4).loc[['enclave', 'mixed', 'native']]
by_income = t.groupby(['group', 'income_q'], observed=True)[['res', 'act', 'away', 'comp_in']].mean().round(4)
counts = t.groupby(['group', 'income_q'], observed=True).size()

t.round(5).to_csv(os.path.join(OUT, 'tract_exposure_measures.csv'), index_label='tract10')
summary = {'tracts': n, 'county_foreign_born_share': round(float(P), 4), 'quartiles': [round(float(q1), 4), round(float(q3), 4)],
           'devices': int(t.devices.sum()), 'county': county, 'by_group': by_group.to_dict(orient='index'),
           'activity_space_spread_by_group': spread.to_dict(orient='index'),
           'by_group_income': {f'{g}|{q}': v for (g, q), v in by_income.to_dict(orient='index').items()},
           'tracts_by_group_income': {f'{g}|{q}': int(c) for (g, q), c in counts.items()},
           'origins': origins, 'neighborhood_patterns_comparison': cmp_, 'time_away_by_destination_type': type_shares,
           'corr_tract_measures': t[['res', 'dist', 'act', 'away']].corr().round(3).to_dict()}
json.dump(summary, open(os.path.join(OUT, 'exposure_summary.json'), 'w'), indent=1, default=str)
print(json.dumps(summary, indent=1, default=str))
