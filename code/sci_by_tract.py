"""sci_by_tract.py

Puts the Social Connectedness Index (SCI, January 2026 release) on King County's 2010 census tracts and
tests whether enclave tracts have stronger ties to their residents' countries of birth.

Run:  python3 sci_by_tract.py "<path to the project's Data folder>"     (needs numpy and pandas)

Steps
  1. Tract-to-ZCTA weights. Each 2010 block is placed in its 2010 ZCTA by the LODES block crosswalk and
     weighted by the workers who live there (LODES RAC, 2018). A tract's weight on a ZCTA is the share of its
     resident workers living in that ZCTA. ZCTAs missing from the SCI are dropped and the weights rescaled.
  2. Tract-level SCI to each country = weighted mean of its ZCTAs' SCI (the release's own aggregation rule
     weights by population shares; here each piece of a tract takes its ZCTA's value - approximate matching).
  3. Countries of birth by tract from ACS 2015-19 table B05006, matched to SCI's ISO2 codes. China, Hong Kong,
     Macau, Iran, Cuba and Syria are not in the SCI; regional "other" rows are left out.
  4. Tests
     a. Across tracts, for each large origin country: rank correlation of the tract's SCI to that country with
        the share of the tract's residents born there.
     b. Tract-by-country panel with tract and country fixed effects: log SCI on the percent of residents born
        in that country.
     c. Enclave, mixed and native tracts (the paper's Table 1 rule: quartiles of the foreign-born share over
        the 397 populated tracts): ties to King County's immigrant origins (county-wide mix of countries) and to
        the tract's own residents' origins.

Outputs (public data, so they stay in the project folder):
  Data/crosswalks/tract10_zcta10_kc_resident_workers.csv
  Data/Facebook Social Connectedness Index/derived/sci_tract2010_country_kc.csv
  Data/Facebook Social Connectedness Index/derived/sci_enclave_tests.json
"""
import sys, os, json
import numpy as np
import pandas as pd

DATA = sys.argv[1] if len(sys.argv) > 1 else 'Data'
SCI_DIR = os.path.join(DATA, 'Facebook Social Connectedness Index')
OUT = os.path.join(SCI_DIR, 'derived')
os.makedirs(OUT, exist_ok=True)
COUNTY = '53033'

# ACS B05006 country rows -> ISO2 (country rows only; regional "Other ..." rows and sub-rows of the UK are skipped)
ISO2 = {
    'Ireland': 'IE', 'Denmark': 'DK', 'Norway': 'NO', 'Sweden': 'SE', 'United Kingdom (inc. Crown Dependencies)': 'GB',
    'Austria': 'AT', 'Belgium': 'BE', 'France': 'FR', 'Germany': 'DE', 'Netherlands': 'NL', 'Switzerland': 'CH',
    'Greece': 'GR', 'Italy': 'IT', 'Portugal': 'PT', 'Spain': 'ES', 'Albania': 'AL', 'Belarus': 'BY',
    'Bosnia and Herzegovina': 'BA', 'Bulgaria': 'BG', 'Croatia': 'HR', 'Hungary': 'HU', 'Latvia': 'LV',
    'Lithuania': 'LT', 'North Macedonia (Macedonia)': 'MK', 'Moldova': 'MD', 'Poland': 'PL', 'Romania': 'RO',
    'Russia': 'RU', 'Serbia': 'RS', 'Ukraine': 'UA', 'China, excluding Hong Kong and Taiwan': 'CN',
    'Hong Kong': 'HK', 'Taiwan': 'TW', 'Japan': 'JP', 'Korea': 'KR', 'Afghanistan': 'AF', 'Bangladesh': 'BD',
    'India': 'IN', 'Iran': 'IR', 'Kazakhstan': 'KZ', 'Nepal': 'NP', 'Pakistan': 'PK', 'Sri Lanka': 'LK',
    'Uzbekistan': 'UZ', 'Burma': 'MM', 'Cambodia': 'KH', 'Indonesia': 'ID', 'Laos': 'LA', 'Malaysia': 'MY',
    'Philippines': 'PH', 'Singapore': 'SG', 'Thailand': 'TH', 'Vietnam': 'VN', 'Armenia': 'AM', 'Iraq': 'IQ',
    'Israel': 'IL', 'Jordan': 'JO', 'Kuwait': 'KW', 'Lebanon': 'LB', 'Saudi Arabia': 'SA', 'Syria': 'SY',
    'Turkey': 'TR', 'Yemen': 'YE', 'Eritrea': 'ER', 'Ethiopia': 'ET', 'Kenya': 'KE', 'Somalia': 'SO',
    'Uganda': 'UG', 'Zimbabwe': 'ZW', 'Cameroon': 'CM', 'Congo': 'CG', 'Democratic Republic of Congo (Zaire)': 'CD',
    'Egypt': 'EG', 'Morocco': 'MA', 'Sudan': 'SD', 'South Africa': 'ZA', 'Cabo Verde': 'CV', 'Ghana': 'GH',
    'Liberia': 'LR', 'Nigeria': 'NG', 'Senegal': 'SN', 'Sierra Leone': 'SL', 'Australia': 'AU', 'Fiji': 'FJ',
    'Bahamas': 'BS', 'Barbados': 'BB', 'Cuba': 'CU', 'Dominica': 'DM', 'Dominican Republic': 'DO', 'Grenada': 'GD',
    'Haiti': 'HT', 'Jamaica': 'JM', 'St. Vincent and the Grenadines': 'VC', 'Trinidad and Tobago': 'TT',
    'Belize': 'BZ', 'Costa Rica': 'CR', 'El Salvador': 'SV', 'Guatemala': 'GT', 'Honduras': 'HN', 'Mexico': 'MX',
    'Nicaragua': 'NI', 'Panama': 'PA', 'Argentina': 'AR', 'Bolivia': 'BO', 'Brazil': 'BR', 'Chile': 'CL',
    'Colombia': 'CO', 'Ecuador': 'EC', 'Guyana': 'GY', 'Peru': 'PE', 'Uruguay': 'UY', 'Venezuela': 'VE',
    'Canada': 'CA',
}


def read_acs(table):
    d = pd.read_csv(os.path.join(DATA, 'acs', f'{table}_acs5_2019_tracts_53033.csv'), dtype={'GEOID': str})
    lab = pd.read_csv(os.path.join(DATA, 'acs', f'{table}_acs5_2019_tracts_53033_labels.csv'))
    return d, dict(zip(lab.variable, lab.label))


# ---- 1. tract -> ZCTA weights (resident workers) ------------------------------------------------------
xw = pd.read_csv(os.path.join(DATA, 'lodes', 'wa_xwalk.csv.gz'), dtype=str, usecols=['tabblk2010', 'cty', 'trct', 'zcta'])
xw = xw[xw.cty == COUNTY]
rac = pd.read_csv(os.path.join(DATA, 'lodes', 'wa_rac_S000_JT00_2018.csv.gz'), dtype={'h_geocode': str},
                  usecols=['h_geocode', 'C000'])
blk = xw.merge(rac, left_on='tabblk2010', right_on='h_geocode', how='left')
blk['C000'] = blk.C000.fillna(0)
tz = blk.groupby(['trct', 'zcta'], as_index=False).C000.sum()
tz = tz[tz.C000 > 0].copy()

sci_z = pd.read_csv(os.path.join(SCI_DIR, 'all_region_to_country', 'us_zcta_to_country.csv'),
                    dtype={'user_region': str, 'friend_region': str})
sci_z = sci_z[sci_z.user_region.isin(set(tz.zcta))]
tz['in_sci'] = tz.zcta.isin(set(sci_z.user_region))
coverage = tz.loc[tz.in_sci, 'C000'].sum() / tz.C000.sum()
tz['weight'] = np.where(tz.in_sci, tz.C000, 0)
tz['weight'] = tz.weight / tz.groupby('trct').weight.transform('sum')
tz.rename(columns={'trct': 'tract10', 'zcta': 'zcta10', 'C000': 'resident_workers'}).to_csv(
    os.path.join(DATA, 'crosswalks', 'tract10_zcta10_kc_resident_workers.csv'), index=False)

# ---- 2. tract-level SCI to each country ------------------------------------------------------------------
m = tz[tz.in_sci].merge(sci_z[['user_region', 'friend_region', 'scaled_sci']], left_on='zcta', right_on='user_region')
m['w_sci'] = m.weight * m.scaled_sci
sci_t = m.groupby(['trct', 'friend_region'], as_index=False).w_sci.sum()
sci_t.columns = ['tract10', 'country', 'sci']

# ---- 3. countries of birth (ACS B05006) and the Table 1 groups ----------------------------------------------
b6, lab6 = read_acs('B05006')
leaf = {v: l.split('!!')[-1].rstrip(':') for v, l in lab6.items() if v.endswith('E')}   # rows with sub-rows end in ':'
cols = {v: ISO2[n] for v, n in leaf.items() if n in ISO2}
born = b6[['GEOID'] + list(cols)].melt(id_vars='GEOID', var_name='var', value_name='born')
born['country'] = born['var'].map(cols)
born = born.groupby(['GEOID', 'country'], as_index=False).born.sum()
fb_total = b6.set_index('GEOID')['B05006_001E']
b2, _ = read_acs('B05002')
b1, _ = read_acs('B01003')
t = b2[['GEOID', 'B05002_001E', 'B05002_013E']].merge(b1[['GEOID', 'B01003_001E']], on='GEOID')
t = t[t.B05002_001E > 0].copy()
t['fb_share'] = t.B05002_013E / t.B05002_001E
q1, q3 = np.quantile(t.fb_share, [0.25, 0.75])            # same as R's type-7 quantile
t['group'] = np.where(t.fb_share > q3, 'enclave', np.where(t.fb_share <= q1, 'native', 'mixed'))

sci_countries = set(sci_t.country)
in_both = sorted(set(cols.values()) & sci_countries)
county_born = born.groupby('country').born.sum()
covered_share = county_born[county_born.index.isin(in_both)].sum() / fb_total.sum()

panel = (pd.MultiIndex.from_product([t.GEOID, in_both], names=['tract10', 'country']).to_frame(index=False)
         .merge(sci_t, on=['tract10', 'country'], how='left')
         .merge(born.rename(columns={'GEOID': 'tract10'}), on=['tract10', 'country'], how='left')
         .merge(t[['GEOID', 'B01003_001E', 'group']].rename(columns={'GEOID': 'tract10'}), on='tract10'))
panel['born'] = panel.born.fillna(0)
missing_sci = int(panel.sci.isna().sum())
panel = panel.dropna(subset=['sci'])
panel['pct_born'] = 100 * panel.born / panel.B01003_001E
panel['log_sci'] = np.log(panel.sci)
out = sci_t.merge(born.rename(columns={'GEOID': 'tract10', 'born': 'residents_born_there'}),
                  on=['tract10', 'country'], how='left')
out.to_csv(os.path.join(OUT, 'sci_tract2010_country_kc.csv'), index=False)

# ---- 4a. rank correlations for the largest origin countries ------------------------------------------------
top = county_born[county_born.index.isin(in_both)].sort_values(ascending=False).head(15)
corr = {}
for c in top.index:
    p = panel[panel.country == c]
    corr[c] = round(float(p.log_sci.rank().corr(p.pct_born.rank())), 3)

# ---- 4b. tract and country fixed effects (balanced panel: two-way demeaning) -------------------------------
bal = panel.groupby('tract10').country.transform('size') == len(in_both)
fe = panel[bal].copy()
for v in ('log_sci', 'pct_born'):
    fe[v + '_dm'] = (fe[v] - fe.groupby('tract10')[v].transform('mean') - fe.groupby('country')[v].transform('mean')
                     + fe[v].mean())
slope = float((fe.log_sci_dm * fe.pct_born_dm).sum() / (fe.pct_born_dm ** 2).sum())
within_r2 = float(np.corrcoef(fe.log_sci_dm, fe.pct_born_dm)[0, 1] ** 2)
resid = fe.log_sci_dm - slope * fe.pct_born_dm
sxx = float((fe.pct_born_dm ** 2).sum())


def cluster_se(by):   # cluster-robust standard error of the slope, clustered by tract or by country
    s = (fe.pct_born_dm * resid).groupby(fe[by]).sum()
    return float(np.sqrt((s ** 2).sum() / sxx ** 2 * len(s) / (len(s) - 1)))

# ---- 4c. enclave, mixed and native tracts -------------------------------------------------------------------
pi = county_born[in_both] / county_born[in_both].sum()          # county-wide mix of origin countries
panel['pi'] = panel.country.map(pi)
own = panel.assign(fb_cov=panel.groupby('tract10').born.transform('sum'))
own = own[own.fb_cov > 0]
tr = pd.DataFrame({
    'ties_county_mix': panel.groupby('tract10').apply(lambda d: np.log((d.pi * d.sci).sum() / d.pi.sum())),
    'ties_own_origins': own.groupby('tract10').apply(lambda d: np.log((d.born * d.sci).sum() / d.born.sum())),
})
us = sci_t[sci_t.country == 'US'].set_index('tract10').sci
tr['ties_us'] = np.log(us.reindex(tr.index))
tr = tr.join(t.set_index('GEOID')[['group', 'fb_share']])
tr['own_premium'] = tr.ties_own_origins - tr.ties_county_mix
groups = {}
for g, d in tr.groupby('group'):
    groups[g] = {k: round(float(d[k].mean()), 3) for k in ('ties_county_mix', 'ties_own_origins', 'own_premium', 'ties_us')}
    groups[g]['tracts'] = int(len(d))


def ratio(a, b, k):
    return round(float(np.exp(groups[a][k] - groups[b][k])), 2)


def welch_t(a, b, k):   # t statistic for the difference in group means
    x, y = tr.loc[tr.group == a, k].dropna(), tr.loc[tr.group == b, k].dropna()
    return round(float((x.mean() - y.mean()) / np.sqrt(x.var() / len(x) + y.var() / len(y))), 1)


res = {
    'zcta_coverage_of_resident_workers': round(float(coverage), 4),
    'tracts': int(len(t)), 'quartiles_fb_share': [round(float(q1), 4), round(float(q3), 4)],
    'group_sizes': {k: int(v) for k, v in t.group.value_counts().items()},
    'countries_matched_acs_and_sci': len(in_both),
    'share_of_kc_foreign_born_in_matched_countries': round(float(covered_share), 3),
    'tract_country_pairs_without_sci': missing_sci,
    'rank_corr_sci_vs_pct_born_top15': corr,
    'fe_slope_log_sci_per_pct_point_born': round(slope, 4), 'fe_within_r2': round(within_r2, 3),
    'fe_se_cluster_tract': round(cluster_se('tract10'), 4), 'fe_se_cluster_country': round(cluster_se('country'), 4),
    'fe_tracts': int(fe.tract10.nunique()), 'fe_countries': int(fe.country.nunique()),
    'groups': groups,
    'enclave_vs_native_ratio': {k: ratio('enclave', 'native', k) for k in ('ties_county_mix', 'ties_own_origins', 'ties_us')},
    'mixed_vs_native_ratio': {k: ratio('mixed', 'native', k) for k in ('ties_county_mix', 'ties_own_origins', 'ties_us')},
    'enclave_vs_native_t': {k: welch_t('enclave', 'native', k) for k in ('ties_county_mix', 'ties_own_origins', 'own_premium', 'ties_us')},
    'corr_fb_share_vs_ties_county_mix': round(float(tr.fb_share.corr(tr.ties_county_mix)), 3),
}
json.dump(res, open(os.path.join(OUT, 'sci_enclave_tests.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
