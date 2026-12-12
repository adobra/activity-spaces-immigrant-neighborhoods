"""p2_counterfactual.py - a benchmark that keeps both margins and the distance decay but removes the association
between the compositions of origin and destination.

1. PPML of the relational strengths of the ordered pairs of different tracts, with origin and destination fixed
   effects, the distance spline, and an association term: the four identified type interactions (as in S2 Table A),
   or the linear-by-linear term pi_j * pi_k.
2. The counterfactual table keeps the fitted distance decay, sets the association to zero, and is rescaled by
   iterative proportional fitting to the observed row sums (each origin's time away from home) and column sums (the
   time each destination receives).
3. Away-from-home exposure under the counterfactual, the county gap, the enclave-native difference, and the
   departures of trips out and visitors in, by type.
"""
import json
import time

import numpy as np

from p2_common import OUT, load, county_gap, ipf, ppml_fe, ns_basis

S = load()
n, o, d, Th, typ, pi, pop, fb = S['n'], S['o'], S['d'], S['Th'], S['typ'], S['pi'], S['pop'], S['fb']
y = Th[o, d]
R = np.bincount(o, weights=y, minlength=n)              # time away from home (share of all time)
Cm = np.bincount(d, weights=y, minlength=n)             # time received from other tracts
ld = np.log(S['D'][o, d])
Bd, knots = ns_basis(ld, 4)
inter = np.column_stack([((typ[o] == k[0]) & (typ[d] == k[2])).astype(float) for k in ('E2E', 'E2M', 'M2E', 'M2M')])
lbl = (pi[o] - pi.mean()) * (pi[d] - pi.mean()) / pi.var()
groups = [(o, n), (d, n)]
G = {k: typ == k for k in 'EMN'}


def exposure(W, popw=False):
    """Away-from-home exposure of the residents of each tract (outward) and foreign-born share of the visitors'
    home tracts (inward), from off-diagonal flows W given on the pairs (o, d)."""
    rs = np.bincount(o, weights=W, minlength=n)
    out = np.bincount(o, weights=W * pi[d], minlength=n) / rs
    Wp = W * pop[o]
    cs = np.bincount(d, weights=Wp, minlength=n)
    inn = np.bincount(d, weights=Wp * pi[o], minlength=n) / cs
    return out, inn


def summary(out, inn, ref_out=None, ref_in=None):
    r = dict(gap=county_gap(out, fb, pop), EN=100 * (out[G['E']].mean() - out[G['N']].mean()))
    if ref_out is not None:
        for k in 'EMN':
            r['dep_out_' + k] = 100 * (ref_out[G[k]] - out[G[k]]).mean()
            r['dep_in_' + k] = 100 * (ref_in[G[k]] - inn[G[k]]).mean()
    return r


obs_out, obs_in = exposure(y)
assert np.allclose(obs_out, S['ex'].away.values, atol=1e-4), np.abs(obs_out - S['ex'].away.values).max()
res = {'observed': summary(obs_out, obs_in)}
t0 = time.time()
fits = {}
for lab, X, k_assoc in (('types', np.column_stack([inter, Bd]), 4), ('linear_by_linear', np.column_stack([lbl, Bd]), 1),
                        ('none', Bd, 0)):
    beta, mu, Xt, it = ppml_fe(y, X, groups)
    fits[lab] = beta
    W0 = np.exp(Bd @ beta[k_assoc:])                    # distance decay of this fit, association set to zero
    Wc = ipf(W0, R, Cm, o, d, n)
    cf_out, cf_in = exposure(Wc)
    r = summary(cf_out, cf_in, obs_out, obs_in)
    r['excess_gap'] = res['observed']['gap'] - r['gap']
    r['excess_EN'] = res['observed']['EN'] - r['EN']
    r['assoc_coef'] = beta[:k_assoc].round(4).tolist()
    if lab == 'types':
        r['psi_EN'] = float(beta[0])
    res['counterfactual_' + lab] = r
    print(lab, 'fitted in %.1f s' % (time.time() - t0), flush=True)
# the gravity benchmark of the main text, for comparison
g_out = S['bm'].gravity_out.values
g_in = S['bm'].gravity_in.values
r = summary(g_out, g_in, obs_out, obs_in)
r['excess_gap'] = res['observed']['gap'] - r['gap']
r['excess_EN'] = res['observed']['EN'] - r['EN']
res['gravity_benchmark_main'] = r
# person-weighted variant: flows scaled by the population of the origin
yp = y * pop[o]
Rp = np.bincount(o, weights=yp, minlength=n)
Cp = np.bincount(d, weights=yp, minlength=n)
beta, mu, Xt, it = ppml_fe(yp / yp.mean(), np.column_stack([inter, Bd]), groups)
Wc = ipf(np.exp(Bd @ beta[4:]), Rp, Cp, o, d, n)
cf_out, cf_in = exposure(Wc)
r = summary(cf_out, cf_in, obs_out, obs_in)
r['excess_gap'] = res['observed']['gap'] - r['gap']
r['psi_EN'] = float(beta[0])
res['counterfactual_types_population_weighted'] = r
json.dump(res, open(OUT + '/out_counterfactual.json', 'w'), indent=1)
for k, v in res.items():
    print(k, {a: round(b, 3) if isinstance(b, float) else b for a, b in v.items()})
