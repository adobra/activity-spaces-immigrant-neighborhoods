"""sci_twoway_se.py - standard errors of the tract-by-country regression of sci_by_tract.py (test 4b) with clustering by
tract, by country, by ZIP code area, and two-way (public data, so the results stay in the project folder).

Run:  python3 sci_twoway_se.py "<path to the project's Data folder>"

The regression is the one of sci_by_tract.py: on the balanced tract-by-country panel, the log of the tract's SCI to a
country on the percentage of the tract's residents born there, with tract and country fixed effects (two-way
demeaning). Because the SCI is measured for ZIP code areas (ZCTAs), tracts that lie mostly in the same ZCTA share
most of their SCI values. Each tract is assigned the ZCTA where most of its resident workers live. Two-way clustered
variances follow Cameron, Gelbach and Miller (2011): V(A) + V(B) - V(A and B).
Writes Data/Facebook Social Connectedness Index/derived/sci_twoway_se.json.
"""
import sys, os, json
import numpy as np
import pandas as pd


def main(data):
    sci_dir = os.path.join(data, 'Facebook Social Connectedness Index', 'derived')
    s = pd.read_csv(os.path.join(sci_dir, 'sci_tract2010_country_kc.csv'), dtype={'tract10': str})
    b2 = pd.read_csv(os.path.join(data, 'acs', 'B05002_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str})
    b1 = pd.read_csv(os.path.join(data, 'acs', 'B01003_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str})
    t = b2[['GEOID', 'B05002_001E']].merge(b1[['GEOID', 'B01003_001E']], on='GEOID')
    t = t[t.B05002_001E > 0]
    in_both = sorted(s.loc[s.residents_born_there.notna(), 'country'].unique())
    panel = (pd.MultiIndex.from_product([t.GEOID, in_both], names=['tract10', 'country']).to_frame(index=False)
             .merge(s[['tract10', 'country', 'sci', 'residents_born_there']], on=['tract10', 'country'], how='left')
             .merge(t[['GEOID', 'B01003_001E']].rename(columns={'GEOID': 'tract10'}), on='tract10'))
    panel['born'] = panel.residents_born_there.fillna(0)
    panel = panel.dropna(subset=['sci'])
    panel['pct_born'] = 100 * panel.born / panel.B01003_001E
    panel['log_sci'] = np.log(panel.sci)
    bal = panel.groupby('tract10').country.transform('size') == len(in_both)
    fe = panel[bal].copy()
    for v in ('log_sci', 'pct_born'):
        fe[v + '_dm'] = (fe[v] - fe.groupby('tract10')[v].transform('mean') - fe.groupby('country')[v].transform('mean')
                         + fe[v].mean())
    sxx = float((fe.pct_born_dm ** 2).sum())
    slope = float((fe.log_sci_dm * fe.pct_born_dm).sum() / sxx)
    fe['u'] = fe.pct_born_dm * (fe.log_sci_dm - slope * fe.pct_born_dm)
    xw = pd.read_csv(os.path.join(data, 'crosswalks', 'tract10_zcta10_kc_resident_workers.csv'), dtype=str)
    xw['resident_workers'] = xw.resident_workers.astype(float)
    if 'in_sci' in xw.columns:
        xw = xw[xw.in_sci.astype(str).str.lower().isin(['true', '1'])]
    main_z = xw.sort_values('resident_workers', ascending=False).drop_duplicates('tract10').set_index('tract10').zcta10
    fe['zcta'] = fe.tract10.map(main_z).fillna('none')

    def v_one(keys):
        g = fe.groupby(keys).u.sum(); G = len(g)
        return float((g ** 2).sum() / sxx ** 2 * G / (G - 1)), G

    vt, Gt = v_one('tract10'); vc, Gc = v_one('country'); vz, Gz = v_one('zcta')
    vtc, _ = v_one(['tract10', 'country']); vzc, _ = v_one(['zcta', 'country'])
    R = dict(slope=slope, observations=int(len(fe)), tracts=int(fe.tract10.nunique()), countries=int(fe.country.nunique()),
             zctas=int(Gz),
             se_tract=np.sqrt(vt), se_country=np.sqrt(vc), se_zcta=np.sqrt(vz),
             se_twoway_tract_country=np.sqrt(max(vt + vc - vtc, vt, vc)),
             se_twoway_zcta_country=np.sqrt(max(vz + vc - vzc, vz, vc)))
    R = {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in R.items()}
    json.dump(R, open(os.path.join(sci_dir, 'sci_twoway_se.json'), 'w'), indent=1)
    print(json.dumps(R, indent=1))


if __name__ == '__main__':
    main(sys.argv[1])
