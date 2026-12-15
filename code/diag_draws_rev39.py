"""diag_draws_rev39.py - posterior draws of the identified quantities of every network regression refitted with the
diagonal of the latent matrix redrawn at every iteration (AME_DIAG=1, revision 38), for the numbers of revision 39.
Read with Python (no R needed). Only draws of regression and variance parameters and of quantities computed from them
and from the type averages of the tract effects are written: no tract-level or device-level values.

Run on the computer that holds the fits, with PROJECT_DIR and SAFEGRAPH_DIR set (see the README), or with the
folders given as --project and --private:
  python3 code/diag_draws_rev39.py
Inputs
  <private>/diag/ame/fits/model1_tob.rds ... model6_tob.rds     models of ame_models.R
  <private>/diag/ame/rev12/<run>.rds                            m7-m10, m5s2-m5s4, m6s2-m6s4 (ame_models_rev12.R)
  <private>/ame/rev12/m5rrl.rds, m6rrl.rds                      row-rank likelihood (not refitted: it redraws the diagonal)
  <private>/diag/review5/fits/*.rds                             fits of review5_network.R
  <private>/diag/review5/fits_more/*.rds                        fits of review5_network_more.R
  <private>/ame/theta_397.csv                                   tract order (first column only)
  <project>/Analysis/ame/inputs/nodal_covariates.csv
Outputs, in <project>/Analysis/diag/
  draws_rev39.csv.gz           run, draw, parameter, value: the saved draws after the first 100 of each chain (900 per
                               fit), for every fit except the jackknife replicates
  jackknife_means_rev39.csv    spec, run, tracts, parameter, mean: posterior means of the 80 jackknife replicates
Needs numpy and pandas; read_rds.py must be in the same folder.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

TYPES = ['M2N', 'E2N', 'N2M', 'M2M', 'E2M', 'N2E', 'M2E', 'E2E']
ONE_DYAD = {'m1': 'dist', 'm2': 'comm'}      # models (1) and (2) have one dyadic covariate, which amen calls '.dyad'
RUNS12 = ['m7', 'm8', 'm9', 'm10', 'm5s2', 'm5s3', 'm5s4', 'm6s2', 'm6s3', 'm6s4']
JK_KEYS = ['psi_EN', 'psi_MN', 'psi_EM', 'delta_E2N', 'delta_N2E', 'delta_E2E', 'n2e_minus_e2n', 'cyclic', 'race',
           'dist', 'va', 'vb', 've']


def rget(obj, key):
    try:
        return obj[key]
    except Exception:  # noqa: BLE001
        return None


def draws_of(fit, lab, matrix_frame, run, drop=100):
    B = matrix_frame(fit['BETA'])
    raw = list(B.columns)
    stripped = [ONE_DYAD.get(run, 'dyad') if c == '.dyad' else re.sub(r'\.(row|col|dyad|node)$', '', c) for c in raw]
    dup = {s for s in stripped if stripped.count(s) > 1}
    B.columns = [r if s in dup else s for r, s in zip(raw, stripped)]
    V = matrix_frame(fit['VC'])
    out = pd.concat([B, V], axis=1).iloc[drop:].reset_index(drop=True)
    bt = lambda t: out[t].values if t in out.columns else np.zeros(len(out))  # noqa: E731
    has_types = all(t in out.columns for t in TYPES) or 'typeE.row' in out.columns
    if not has_types:
        return out
    out['psi_EN'] = bt('E2E') - bt('E2N') - bt('N2E')
    out['psi_MN'] = bt('M2M') - bt('M2N') - bt('N2M')
    out['psi_EM'] = bt('E2E') + bt('M2M') - bt('E2M') - bt('M2E')
    A_, B_ = rget(fit, 'ADRAWS'), rget(fit, 'BDRAWS')
    if A_ is None or B_ is None:
        out['cyclic'] = ((bt('E2M') - bt('M2E')) + (bt('M2N') - bt('N2M')) + (bt('N2E') - bt('E2N'))) / 6
        return out
    A = A_.array()[drop:]
    Bd = B_.array()[drop:]
    am = {g: A[:, lab == g].mean(axis=1) for g in 'EMN'}
    bm = {g: Bd[:, lab == g].mean(axis=1) for g in 'EMN'}
    for g in 'EMN':
        out['abar_' + g] = am[g]
        out['bbar_' + g] = bm[g]
    if 'typeE.row' in out.columns:                    # type indicators as row and column covariates (typ_6)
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


def main(private, project, drop):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from read_rds import read_rds, matrix_frame
    ids = pd.read_csv(os.path.join(private, 'ame', 'theta_397.csv'), dtype=str, usecols=[0]).iloc[:, 0].tolist()
    nod = pd.read_csv(os.path.join(project, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'),
                      dtype={'tract10': str}).set_index('tract10')
    lab = nod.loc[ids, 'group'].map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    dg = os.path.join(private, 'diag')
    files = [('m%d' % k, os.path.join(dg, 'ame', 'fits', 'model%d_tob.rds' % k)) for k in range(1, 7)]
    files += [(r, os.path.join(dg, 'ame', 'rev12', r + '.rds')) for r in RUNS12]
    files += [(r, os.path.join(private, 'ame', 'rev12', r + '.rds')) for r in ('m5rrl', 'm6rrl')]
    for sub in ('fits', 'fits_more'):
        files += [(os.path.basename(f)[:-4], f) for f in sorted(glob.glob(os.path.join(dg, 'review5', sub, '*.rds')))]
    out_dir = os.path.join(project, 'Analysis', 'diag')
    os.makedirs(out_dir, exist_ok=True)
    parts, jk = [], []
    for run, path in files:
        if not os.path.exists(path):
            print('missing, skipped:', path, flush=True)
            continue
        fit = read_rds(path)
        keep = np.ones(len(ids), bool)
        st = rget(fit, 'settings')
        k = rget(st, 'keep') if st is not None else None
        if k is not None and hasattr(k, 'data') and len(k.data) == len(ids):
            keep = np.asarray(k.data).astype(bool)
        D = draws_of(fit, lab[keep], matrix_frame, run, drop)
        if run.startswith(('jk6_', 'jkr_')):
            spec = 'full' if run.startswith('jk6_') else 'full_race'
            for c in JK_KEYS:
                if c in D.columns:
                    jk.append(dict(spec=spec, run=run, tracts=int(keep.sum()), parameter=c, mean=D[c].mean()))
            print('%-8s jackknife replicate, %d tracts' % (run, keep.sum()), flush=True)
            continue
        D['draw'] = np.arange(drop + 1, drop + 1 + len(D))
        parts.append(D.melt(id_vars='draw', var_name='parameter', value_name='value').assign(run=run))
        print('%-8s %4d draws, %2d quantities' % (run, len(D), D.shape[1] - 1), flush=True)
    pd.concat(parts)[['run', 'draw', 'parameter', 'value']].to_csv(
        os.path.join(out_dir, 'draws_rev39.csv.gz'), index=False, float_format='%.6g')
    pd.DataFrame(jk).to_csv(os.path.join(out_dir, 'jackknife_means_rev39.csv'), index=False, float_format='%.6g')
    print('wrote draws_rev39.csv.gz and jackknife_means_rev39.csv in', out_dir, flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--private', default=os.path.join(
        os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data')), 'derived'))
    ap.add_argument('--project', default=os.environ.get('PROJECT_DIR', os.getcwd()))
    ap.add_argument('--drop', type=int, default=100)
    a = ap.parse_args()
    main(a.private, a.project, a.drop)
