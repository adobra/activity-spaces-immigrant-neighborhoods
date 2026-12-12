"""p2_acs_error.py - residential gap corrected for the sampling error of the ACS foreign-born shares: the
sampling variance of each tract's share, from the ACS margins of error (B05002), is subtracted from the
population-weighted variance of the shares across tracts."""
import json

import numpy as np
import pandas as pd

from p2_common import U, OUT, load, county_gap

S = load()
a = pd.read_csv(U + '/Data/acs/B05002_acs5_2019_tracts_53033.csv', dtype={'GEOID': str}).set_index('GEOID').loc[S['ids']]
N, Nm = a.B05002_001E.values.astype(float), a.B05002_001M.values.astype(float)
F, Fm = a.B05002_013E.values.astype(float), a.B05002_013M.values.astype(float)
p = F / N
seF, seN = Fm / 1.645, Nm / 1.645
v = (seF ** 2 - p ** 2 * seN ** 2) / N ** 2                 # ACS formula for a proportion
v = np.where(v > 0, v, (seF ** 2 + p ** 2 * seN ** 2) / N ** 2)
w = N / N.sum()
P = (w * p).sum()
var_obs = (w * (p - P) ** 2).sum()
noise = (w * v).sum()
eta2, eta2_c = var_obs / (P * (1 - P)), (var_obs - noise) / (P * (1 - P))
away = county_gap(S['ex'].away.values, S['fb'], S['pop'])
grav = county_gap(S['bm'].gravity_out.values, S['fb'], S['pop'])
r = dict(P=P, residential_gap=100 * eta2, residential_gap_corrected=100 * eta2_c, share_noise=noise / var_obs,
         rel_gap_away=away / (100 * eta2), rel_gap_away_corrected=away / (100 * eta2_c), excess=away - grav,
         excess_share_of_res=(away - grav) / (100 * eta2), excess_share_of_res_corrected=(away - grav) / (100 * eta2_c))
print({k: round(x, 4) for k, x in r.items()})
json.dump(r, open(OUT + '/out_acs_error.json', 'w'), indent=1)
