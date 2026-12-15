"""review5_network_means.py - posterior means, 95% credible intervals, counts of positive draws (for Bayes factors),
effective sample sizes, and Geweke statistics of the network regressions of review 5, from the saved draws after the
first 100 of each chain (900 draws per fit), as for the fits of the paper. It also recomputes the delete-one-cluster
jackknife from the posterior means of the 40 replicate fits. Read with Python (no R needed). Only summaries of the
identified quantities are written: no tract-level or device-level values.

Run on the computer that holds the fits, with PROJECT_DIR and SAFEGRAPH_DIR set (see the README):
  python3 code/review5/review5_network_means.py
  python3 code/review5/review5_network_means.py --private /path/to/safegraph2_data/derived --project /path/to/project
Inputs
  <private>/review5/fits/*.rds         fits of review5_network.R (sensitivity runs, chains, jackknife replicates)
  <private>/review5/fits_more/*.rds    fits of review5_network_more.R (population-center distances)
  <private>/ame/fits/model6_tob.rds    adjusted model of the paper (first chain)
  <private>/ame/rev12/m10.rds          race-adjusted model of the paper (first chain)
  <private>/ame/theta_397.csv          tract order (first column only)
  <project>/Analysis/ame/inputs/nodal_covariates.csv
Outputs, in <project>/Analysis/sensitivity/review5/
  network_means.csv             run, parameter, mean, lo, hi, n_pos, n, ess, geweke_z
  network_jackknife_means.csv   jackknife estimates and 95% intervals (t with 39 degrees of freedom) from posterior means
Needs numpy and pandas; read_rds.py and ame_from_rds.py must be in <project>/Data.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

TYPES = ['M2N', 'E2N', 'N2M', 'M2M', 'E2M', 'N2E', 'M2E', 'E2E']


def load_helpers(project):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # code/
    from read_rds import read_rds, matrix_frame  # noqa: F401
    from ame_from_rds import ess, geweke  # noqa: F401
    return read_rds, matrix_frame, ess, geweke


def rget(obj, key):
    try:
        return obj[key]
    except Exception:  # noqa: BLE001
        return None


def draws_of(fit, lab, matrix_frame, drop=100):
    B = matrix_frame(fit['BETA'])
    raw = list(B.columns)
    stripped = [re.sub(r'\.(row|col|dyad|node)$', '', c) for c in raw]
    dup = {s for s in stripped if stripped.count(s) > 1}
    B.columns = [r if s in dup else s for r, s in zip(raw, stripped)]
    V = matrix_frame(fit['VC'])
    out = pd.concat([B, V], axis=1).iloc[drop:].reset_index(drop=True)
    bt = lambda t: out[t].values if t in out.columns else np.zeros(len(out))  # noqa: E731
    out['psi_EN'] = bt('E2E') - bt('E2N') - bt('N2E')
    out['psi_MN'] = bt('M2M') - bt('M2N') - bt('N2M')
    out['psi_EM'] = bt('E2E') + bt('M2M') - bt('E2M') - bt('M2E')
    A_, B_ = rget(fit, 'ADRAWS'), rget(fit, 'BDRAWS')
    if A_ is not None and B_ is not None:
        A = A_.array()[drop:]
        Bd = B_.array()[drop:]
        am = {g: A[:, lab == g].mean(axis=1) for g in 'EMN'}
        bm = {g: Bd[:, lab == g].mean(axis=1) for g in 'EMN'}
        if 'typeE.row' in out.columns:                 # type indicators as row and column covariates
            am['E'] = am['E'] + out['typeE.row'].values
            am['M'] = am['M'] + out['typeM.row'].values
            bm['E'] = bm['E'] + out['typeE.col'].values
            bm['M'] = bm['M'] + out['typeM.col'].values
        dl = {}
        for t in TYPES + ['N2N']:
            dl[t] = bt(t) + am[t[0]] + bm[t[2]] - am['N'] - bm['N']
            if t != 'N2N':
                out['delta_' + t] = dl[t]
        out['cyclic'] = ((dl['E2M'] - dl['M2E']) + (dl['M2N'] - dl['N2M']) + (dl['N2E'] - dl['E2N'])) / 6
        out['n2e_minus_e2n'] = dl['N2E'] - dl['E2N']
    return out


def summarize(run, D, ess, geweke):
    rows = []
    for c in D.columns:
        v = D[c].values.astype(float)
        if not np.all(np.isfinite(v)):
            continue
        rows.append(dict(run=run, parameter=c, mean=v.mean(), lo=np.quantile(v, 0.025), hi=np.quantile(v, 0.975),
                         n_pos=int((v > 0).sum()), n=len(v), ess=ess(v), geweke_z=geweke(v)))
    return rows


def main(private, project, drop):
    read_rds, matrix_frame, ess, geweke = load_helpers(project)
    ids = pd.read_csv(os.path.join(private, 'ame', 'theta_397.csv'), dtype=str, usecols=[0]).iloc[:, 0].tolist()
    nod = pd.read_csv(os.path.join(project, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'),
                      dtype={'tract10': str}).set_index('tract10')
    lab = nod.loc[ids, 'group'].map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    out_dir = os.path.join(project, 'Analysis', 'sensitivity', 'review5')
    files = sorted(glob.glob(os.path.join(private, 'review5', 'fits', '*.rds')))
    files += sorted(glob.glob(os.path.join(private, 'review5', 'fits_more', 'pc_*.rds')))
    main_fits = {'main_6': os.path.join(private, 'ame', 'fits', 'model6_tob.rds'),
                 'main_r': os.path.join(private, 'ame', 'rev12', 'm10.rds')}
    rows, jk, chains = [], [], {}
    for run, path in list(main_fits.items()) + [(os.path.basename(f)[:-4], f) for f in files]:
        if not os.path.exists(path):
            print('missing, skipped:', path)
            continue
        fit = read_rds(path)
        keep = np.ones(len(ids), bool)
        st = rget(fit, 'settings')
        k = rget(st, 'keep') if st is not None else None
        if k is not None and hasattr(k, 'data') and len(k.data) == len(ids):
            keep = np.asarray(k.data).astype(bool)
        D = draws_of(fit, lab[keep], matrix_frame, drop)
        if run.startswith(('jk6_', 'jkr_')):
            spec = 'full' if run.startswith('jk6_') else 'full_race'
            for c in ('psi_EN', 'psi_MN', 'psi_EM', 'delta_E2N', 'delta_N2E', 'delta_E2E', 'race', 'dist'):
                if c in D.columns:
                    jk.append(dict(spec=spec, run=run, parameter=c, mean=D[c].mean()))
            print('%-8s jackknife replicate, %d tracts' % (run, keep.sum()), flush=True)
            continue
        rows += summarize(run, D, ess, geweke)
        if run in ('main_r', 'r_s2', 'r_s3', 'r_s4'):
            chains[run] = D
        print('%-8s %4d draws' % (run, len(D)), flush=True)
    if len(chains) == 4:
        common = sorted(set.intersection(*[set(d.columns) for d in chains.values()]))
        pooled = pd.concat([d[common] for d in chains.values()], ignore_index=True)
        rows += [dict(r, ess=np.nan, geweke_z=np.nan) for r in summarize('race_4chains', pooled, ess, geweke)]
    S = pd.DataFrame(rows)
    S.to_csv(os.path.join(out_dir, 'network_means.csv'), index=False, float_format='%.6g')
    J = pd.DataFrame(jk)
    if len(J):
        try:
            from scipy.stats import t as tdist
            tq = lambda g: float(tdist.ppf(0.975, g - 1))  # noqa: E731
        except Exception:  # noqa: BLE001
            tq = lambda g: 2.0227  # noqa: E731  (t quantile with 39 degrees of freedom)
        out = []
        for (spec, par), g in J.groupby(['spec', 'parameter']):
            full = S[(S.run == ('main_6' if spec == 'full' else 'main_r')) & (S.parameter == par)]
            if not len(full):
                continue
            est = float(full['mean'].iloc[0])
            v = g['mean'].values
            G = len(v)
            se = np.sqrt((G - 1) / G * np.sum((v - v.mean()) ** 2))
            out.append(dict(spec=spec, parameter=par, clusters_fitted=G, estimate=est, jackknife_se=se,
                            lo=est - tq(G) * se, hi=est + tq(G) * se, leave_one_out_min=v.min(), leave_one_out_max=v.max()))
        pd.DataFrame(out).to_csv(os.path.join(out_dir, 'network_jackknife_means.csv'), index=False, float_format='%.6g')
    print('wrote network_means.csv (%d rows) and network_jackknife_means.csv' % len(S))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--private', default=os.path.join(
        os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data')), 'derived'))
    ap.add_argument('--project', default=os.environ.get('PROJECT_DIR', os.getcwd()))
    ap.add_argument('--drop', type=int, default=100)
    a = ap.parse_args()
    main(a.private, a.project, a.drop)
