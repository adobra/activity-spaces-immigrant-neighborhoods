#!/usr/bin/env python3
"""network_summaries.py - summaries of the network regressions of the paper, refitted with the latent variables of the
tracts paired with themselves drawn at every iteration (AME_DIAG=1, run_diag_refits.sh): the numbers of Tables 3 and 4
and of S1 Appendix, Tables A to F and I.

Run:  python3 code/network_summaries.py [PROJECT_DIR]
  PROJECT_DIR  the project folder (default: the environment variable PROJECT_DIR, else the working directory)
Inputs, in PROJECT_DIR/Analysis/diag/ (written by diag_draws_rev39.py; also in results/diag/ of this repository)
  draws_rev39.csv.gz           saved posterior draws of every fit: run, draw, parameter, value
  jackknife_means_rev39.csv    posterior means of the 80 fits of the delete-one-cluster jackknife
Outputs, in PROJECT_DIR/Analysis/diag/summaries/
  posterior_summaries.csv      run, parameter, mean, sd, lo and hi (95% credible interval), n (draws), n_pos (draws
                               above zero), ess (effective sample size), geweke (z statistic). The runs pool_<model>
                               pool the four chains of a model.
  bayes_factors.csv            Bayes factors B_{1,0} of the one-sided hypotheses H1: parameter > 0 and H1: parameter < 0
                               for the log odds ratios, the contrasts between types of tract pairs, and their
                               asymmetries: the posterior odds of H1 (the prior odds are one), with the category of
                               the evidence of Kass and Raftery (1995)
  rhat.json                    largest potential scale reduction factor (R-hat) over the four chains of each model,
                               over all parameters and over the identified quantities, with the upper limit of its
                               95% interval
  rhat_per_parameter.json      R-hat and its upper limit for every parameter
  jackknife.csv                delete-one-cluster jackknife over the 40 clusters of tracts: estimate (posterior mean of
                               the fit on all tracts), standard error, 95% interval (t with 39 degrees of freedom),
                               range of the 40 replicates, and the ratio of the standard error to the posterior
                               standard deviation
Runs: m1 to m6 are models 1 to 6 of ame_models.R (m5 the unadjusted model, m6 the adjusted model); m7 to m9 the
unadjusted model with distance, commuting, and income added one at a time, and m10 the race-adjusted model
(ame_models_rev12.R); m5s2 to m5s4, m6s2 to m6s4, r_s2 to r_s4, and s7_2 to s9_4 the other chains of these models; the
other runs are those of review5_network.R and review5_network_more.R. Needs numpy, pandas, and scipy.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import f as fdist, t as tdist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ame_from_rds import ess, geweke  # noqa: E402

PROJ = sys.argv[1] if len(sys.argv) > 1 else os.environ.get('PROJECT_DIR', os.getcwd())
DIAG = os.path.join(PROJ, 'Analysis', 'diag')
OUT = os.path.join(DIAG, 'summaries')
os.makedirs(OUT, exist_ok=True)

D = pd.read_csv(os.path.join(DIAG, 'draws_rev39.csv.gz'))
W = {r: g.pivot(index='draw', columns='parameter', values='value') for r, g in D.groupby('run')}


def gelman(chains, confidence=0.95):
    """Potential scale reduction factor and its upper confidence limit, as coda::gelman.diag (no transformation)."""
    x = np.array(chains)
    m, n = x.shape
    s2 = x.var(axis=1, ddof=1)
    xbar = x.mean(axis=1)
    w = s2.mean()
    b = n * xbar.var(ddof=1)
    muhat = xbar.mean()
    var_w = s2.var(ddof=1) / m
    var_b = 2 * b ** 2 / (m - 1)
    cov_wb = (n / m) * (np.cov(s2, xbar ** 2)[0, 1] - 2 * muhat * np.cov(s2, xbar)[0, 1])
    V = (n - 1) * w / n + (1 + 1 / m) * b / n
    var_V = ((n - 1) ** 2 * var_w + (1 + 1 / m) ** 2 * var_b + 2 * (n - 1) * (1 + 1 / m) * cov_wb) / n ** 2
    df_V = 2 * V ** 2 / var_V
    df_adj = (df_V + 3) / (df_V + 1)
    B_df = m - 1
    W_df = 2 * w ** 2 / var_w
    R2f = (n - 1) / n
    R2r = (1 + 1 / m) * (1 / n) * (b / w)
    return (float(np.sqrt(df_adj * (R2f + R2r))),
            float(np.sqrt(df_adj * (R2f + fdist.ppf((1 + confidence) / 2, B_df, W_df) * R2r))))


def summ(x):
    x = np.asarray(x, float)
    const = np.allclose(x, x[0])
    return dict(mean=x.mean(), sd=x.std(ddof=1), lo=np.quantile(x, .025), hi=np.quantile(x, .975), n=len(x),
                n_pos=int((x > 0).sum()), ess=np.nan if const else ess(x), geweke=np.nan if const else geweke(x))


# ---- posterior summaries of every fit, and of the four chains of each model pooled ---------------------------------------
rows = []
for r, w in W.items():
    for p in w.columns:
        rows.append(dict(run=r, parameter=p, **summ(w[p].values)))
GROUPS = {'unadj': ['m5', 'm5s2', 'm5s3', 'm5s4'], 'adj': ['m6', 'm6s2', 'm6s3', 'm6s4'],
          'race': ['m10', 'r_s2', 'r_s3', 'r_s4'], 'step7': ['m7', 's7_2', 's7_3', 's7_4'],
          'step8': ['m8', 's8_2', 's8_3', 's8_4'], 'step9': ['m9', 's9_2', 's9_3', 's9_4']}
IDENT = ('dist', 'comm', 'mhi', 'transit', 'land', 'dens', 'race', 'va', 'cab', 'vb', 'rho', 've')
rh = {}
for g, runs in GROUPS.items():
    if not all(r in W for r in runs):
        print('skipped %s: not every chain is in the draws' % g)
        continue
    cols = sorted(set.intersection(*[set(W[r].columns) for r in runs]))
    pooled = pd.concat([W[r][cols] for r in runs], ignore_index=True)
    for p in cols:
        rows.append(dict(run='pool_' + g, parameter=p, **summ(pooled[p].values)))
    res = {p: gelman([W[r][p].values for r in runs]) for p in cols if not p.startswith(('abar', 'bbar'))}
    ident = {p: v for p, v in res.items() if p.startswith(('psi_', 'delta_', 'cyclic', 'n2e')) or p in IDENT}
    wa = max(res, key=lambda p: res[p][0])
    wi = max(ident, key=lambda p: ident[p][0])
    rh[g] = dict(all_max=res[wa][0], all_max_up=max(v[1] for v in res.values()), all_worst=wa,
                 ident_max=ident[wi][0], ident_max_up=max(v[1] for v in ident.values()), ident_worst=wi,
                 per=res)
S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUT, 'posterior_summaries.csv'), index=False)
json.dump({g: {k: v for k, v in d.items() if k != 'per'} for g, d in rh.items()},
          open(os.path.join(OUT, 'rhat.json'), 'w'), indent=1)
json.dump({g: {p: v for p, v in d['per'].items()} for g, d in rh.items()},
          open(os.path.join(OUT, 'rhat_per_parameter.json'), 'w'), indent=1)


# ---- Bayes factors -------------------------------------------------------------------------------------------------------
def kass_raftery(b):
    if b < 1:
        return 'None (B < 1)'
    if b <= 3.2:
        return 'Not worth more than a bare mention'
    if b <= 10:
        return 'Substantial'
    if b <= 100:
        return 'Strong'
    return 'Decisive'


bf = []
for r, w in W.items():
    for p in w.columns:
        if not (p.startswith(('psi_', 'delta_')) or p in ('cyclic', 'n2e_minus_e2n')):
            continue
        x = w[p].values
        for side in ('>', '<'):
            h1 = int((x > 0).sum()) if side == '>' else int((x < 0).sum())
            h0 = len(x) - h1
            b = np.inf if h0 == 0 else h1 / h0
            bf.append(dict(run=r, parameter=p, hypothesis='%s %s 0' % (p, side), n=len(x), n_h1=h1,
                           bayes_factor=b, evidence=kass_raftery(b)))
pd.DataFrame(bf).to_csv(os.path.join(OUT, 'bayes_factors.csv'), index=False)

# ---- delete-one-cluster jackknife ------------------------------------------------------------------------------------------
J = pd.read_csv(os.path.join(DIAG, 'jackknife_means_rev39.csv'))
out = []
for (spec, par), g in J.groupby(['spec', 'parameter']):
    full = S[(S.run == ('m6' if spec == 'full' else 'm10')) & (S.parameter == par)]
    if not len(full):
        continue
    est = float(full['mean'].iloc[0])
    v = g['mean'].values
    G = len(v)
    se = np.sqrt((G - 1) / G * np.sum((v - v.mean()) ** 2))
    tq = float(tdist.ppf(0.975, G - 1))
    psd = float(full['sd'].iloc[0])
    out.append(dict(spec=spec, parameter=par, G=G, estimate=est, se=se, lo=est - tq * se, hi=est + tq * se,
                    loo_min=v.min(), loo_max=v.max(), post_sd=psd, se_over_sd=se / psd))
JK = pd.DataFrame(out)
JK.to_csv(os.path.join(OUT, 'jackknife.csv'), index=False)

pd.set_option('display.width', 220)
print(JK.round(3).to_string(index=False))
for g, d in rh.items():
    print(g, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in d.items() if k != 'per'})
print('Wrote', OUT)
