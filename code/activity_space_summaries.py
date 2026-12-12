"""activity_space_summaries.py - aggregate summaries of the device-level activity spaces (activity_spaces.py output)
for the manuscript's figure and table. Reads the private device-level file and writes aggregates only.

Run:  python3 activity_space_summaries.py DEVICE_CSV_GZ PUBDIR
  DEVICE_CSV_GZ  activity_spaces_cpt60.csv.gz (kept outside Dropbox)
  PUBDIR         folder for the aggregate tables (Analysis/activity_spaces)

Writes
  activity_space_size_all_cpt60.csv    mean and quartiles of the number of cells in AS_gamma, all devices
  exposure_change_by_level_cpt60.csv   mean and standard error of e_gamma - e_50 (percentage points) by tract type
                                       and level gamma = 50..100, and the share of devices with |AS_gamma| > 1
  home_overall_summary_cpt60.csv       by tract type: devices, gap-free hours, residential exposure (foreign-born share
                                       of the SafeGraph home tract), exposure over AS_50 (home), AS_100 (overall) and
                                       outside AS_50 (away), with the paired differences and the shares of devices
                                       whose home exposure is above, equal to or below their overall exposure
  type_differences_cpt60.csv           enclave minus native and mixed minus native differences in each exposure
                                       measure, with standard errors (independent samples)
"""
import sys, os, math
import numpy as np
import pandas as pd

src, pub = sys.argv[1], sys.argv[2]
A = pd.read_csv(src)
types = ['enclave', 'mixed', 'native']
G = list(range(50, 101))
rows = []
for t in types + ['all']:
    B = A if t == 'all' else A[A.type == t]
    for g in G:
        d = (B['e%d' % g] - B['e50']) * 100
        rows.append(dict(type=t, gamma=g, n=len(B), diff_mean=d.mean(), diff_se=d.std(ddof=1) / math.sqrt(len(B)),
                         share_multi=float((B['s%d' % g] > 1).mean())))
pd.DataFrame(rows).to_csv(os.path.join(pub, 'exposure_change_by_level_cpt60.csv'), index=False)
sz = []
for g in G:
    s = A['s%d' % g]
    sz.append(dict(gamma=g, n=len(A), mean=s.mean(), q1=s.quantile(.25), median=s.median(), q3=s.quantile(.75),
                   p90=s.quantile(.9), share_multi=float((s > 1).mean())))
pd.DataFrame(sz).to_csv(os.path.join(pub, 'activity_space_size_all_cpt60.csv'), index=False)

summ = []
for t in types + ['all']:
    B = A if t == 'all' else A[A.type == t]
    r = dict(type=t, devices=len(B), hours_median=B.hours.median(), hours_q1=B.hours.quantile(.25),
             hours_q3=B.hours.quantile(.75), cells_median=B.cells.median(), as50_one_cell=float((B.s50 == 1).mean()),
             as95_median=B.s95.median(), as100_median=B.s100.median())
    for k, col in (('residence', 'fb_home'), ('home', 'e50'), ('overall', 'e100'), ('away', 'e_away')):
        v = B[col].dropna() * 100
        r[k + '_mean'] = v.mean(); r[k + '_se'] = v.std(ddof=1) / math.sqrt(len(v)); r[k + '_n'] = len(v)
    for k, col in (('overall', 'e100'), ('away', 'e_away')):
        d = ((B.e50 - B[col]) * 100).dropna()
        se = d.std(ddof=1) / math.sqrt(len(d))
        r['home_minus_%s' % k] = d.mean(); r['home_minus_%s_lo' % k] = d.mean() - 1.96 * se
        r['home_minus_%s_hi' % k] = d.mean() + 1.96 * se; r['home_minus_%s_t' % k] = d.mean() / se
        r['home_above_%s' % k] = float((d > 1e-9).mean()); r['home_below_%s' % k] = float((d < -1e-9).mean())
        r['home_equal_%s' % k] = float((d.abs() <= 1e-9).mean())
        r['abs_diff_below_1pp_%s' % k] = float((d.abs() < 1).mean())
    summ.append(r)
S = pd.DataFrame(summ)
S.to_csv(os.path.join(pub, 'home_overall_summary_cpt60.csv'), index=False)

diffs = []
for col, name in (('fb_home', 'residence'), ('e50', 'home'), ('e100', 'overall'), ('e_away', 'away')):
    for a in ('enclave', 'mixed'):
        x = A.loc[A.type == a, col].dropna() * 100; y = A.loc[A.type == 'native', col].dropna() * 100
        d = x.mean() - y.mean(); se = math.sqrt(x.var(ddof=1) / len(x) + y.var(ddof=1) / len(y))
        diffs.append(dict(measure=name, contrast='%s-native' % a, diff=d, lo=d - 1.96 * se, hi=d + 1.96 * se))
pd.DataFrame(diffs).to_csv(os.path.join(pub, 'type_differences_cpt60.csv'), index=False)
with pd.option_context('display.width', 200, 'display.max_columns', 60):
    print(S.round(3).T.to_string())
    print(pd.DataFrame(diffs).round(3).to_string(index=False))
