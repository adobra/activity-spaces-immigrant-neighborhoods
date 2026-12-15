#!/usr/bin/env python3
"""setup_inputs.py - puts the shared data and results of this repository where the analysis scripts read them, so
that the analyses of tracts and tract pairs can be rerun without the licensed location data.

Run:  python3 code/setup_inputs.py REPO_DIR PROJECT_DIR SAFEGRAPH_DIR [--force]
  REPO_DIR       this repository (its data/ and results/ folders are read)
  PROJECT_DIR    project folder for the scripts (created if needed): Data/ for public inputs, Analysis/ for results
  SAFEGRAPH_DIR  folder for the SafeGraph-derived aggregates that the scripts read (created if needed)
  --force        overwrite existing files; without it the script stops before writing anything if a file exists

Writes
  SAFEGRAPH_DIR/derived/ame/theta_397.csv                relational strengths, 397 x 397, first column the home tract
                                                         (ame_models.R, ame_models_rev12.R, ppml_gravity.py, p2_*.py,
                                                         robustness_rev9.py)
  SAFEGRAPH_DIR/derived/safegraph_pings/theta_cpt60.npz  the same matrix with the device counts (exposure_measures.py,
                                                         ame_inputs.py)
  SAFEGRAPH_DIR/derived/safegraph_pings/pn_combined.npz  relational strengths by period of the day and week and under
                                                         other allocations of the time between pings, device counts,
                                                         and the time diagnostics (p2_pn.py, p2_periods_boot.py)
  SAFEGRAPH_DIR/derived/safegraph_pings/pings_by_local_time.csv   pings by local time (figures/fig_ping_times_rev40.py)
  PROJECT_DIR/Analysis/ame/inputs/nodal_covariates.csv, dyadic_covariates.csv.gz   (as written by ame_inputs.py)
  PROJECT_DIR/Analysis/exposure/tract_exposure_measures.csv   (as written by exposure_measures.py; np_away, which comes
                                                         from the licensed Advan data, is left empty)
  PROJECT_DIR/Analysis/sensitivity/benchmarks_by_tract_rev8.csv, benchmarks_by_tract.csv
  PROJECT_DIR/Analysis/...                               the aggregate results in results/, which the figure scripts read
  PROJECT_DIR/Data/acs/                                  the ACS tables in data/acs/
The files built from the location data cover 398 tracts (the county's unpopulated tract included); these cover the
397 populated tracts, which are all that the scripts use. Public data that are not in the repository (TIGER/Line files,
LODES, the EPA Smart Location Database) come from download_data.R.
"""
import os
import shutil
import sys

import numpy as np
import pandas as pd

FORCE = '--force' in sys.argv
args = [a for a in sys.argv[1:] if a != '--force']
if len(args) != 3:
    sys.exit(__doc__)
REPO, PROJ, SGD = args
D = os.path.join(REPO, 'data')
R = os.path.join(REPO, 'results')
AME = os.path.join(SGD, 'derived', 'ame')
PINGS = os.path.join(SGD, 'derived', 'safegraph_pings')
AN = os.path.join(PROJ, 'Analysis')

# ---- read the shared data ------------------------------------------------------------------------------------------
t = pd.read_csv(os.path.join(D, 'tracts.csv'), dtype={'tract10': str}).set_index('tract10')
ids = list(t.index)
n = len(ids)
pos = pd.Series(np.arange(n), index=ids)
PAIR = {'home_tract10': str, 'dest_tract10': str}
rs = pd.read_csv(os.path.join(D, 'relational_strengths.csv.gz'), dtype=PAIR)
ra = pd.read_csv(os.path.join(D, 'relational_strengths_allocations.csv.gz'), dtype=PAIR)


def matrix(df, col):
    i, j = pos.loc[df.home_tract10].values, pos.loc[df.dest_tract10].values
    assert len(df) == n * n and len(set(zip(i, j))) == n * n
    M = np.zeros((n, n))
    M[i, j] = df[col].values
    return M


theta = matrix(rs, 'theta')
devices = t.devices.values.astype(np.int64)
PERIODS = [('p0', 'weekday_working_hours'), ('p1', 'weekday_evening'), ('p2', 'weekend_holiday'), ('p3', 'night')]
ALLOC = [('mid', 'midpoint'), ('left', 'first_tract'), ('right', 'second_tract'), ('adj', 'neighbor_correction')]

NODAL = ['group', 'pop', 'fb_share', 'land_km2', 'density', 'mhi', 'transit_freq', 'jobs_kc_residents', 'out_degree',
         'in_degree']
EXPOSURE = ['pop', 'fb', 'mhi', 'pi', 'group', 'income_q', 'devices', 'res', 'dist', 'act', 'away', 'home_time',
            'dec_within', 'dec_out', 'dec_in', 'dec_total', 'comp_out', 'comp_in', 'time_out_share', 'time_in_share',
            'np_away']
BENCH = ['gravity_out', 'gravity_in', 'gravity_nojobs_out', 'gravity_nojobs_in', 'gravity_distance_out',
         'gravity_distance_in'] + ['invdist_%s_%s' % (e, s) for e in ('0.5', '1.0', '1.5', '2.0', '3.0')
                                   for s in ('out', 'in')]

# ---- what goes where -------------------------------------------------------------------------------------------------
jobs = []          # (target path, function that writes it)


def add(path, fn):
    jobs.append((path, fn))


def write_theta(path):
    pd.DataFrame(theta, index=pd.Index(ids, name='home_tract10'), columns=ids).to_csv(path)


def write_cpt(path):
    np.savez(path, geoids=np.array(ids), theta=theta, devices=devices, tau=60, min_hours=1.0)


def write_pn(path):
    res = {'geoids': np.array(ids), 'min_hours': 1.0, 'theta_cpt': theta, 'devices_cpt': devices}
    for k, name in ALLOC:
        res['theta_' + k] = matrix(ra, 'theta_' + name)
        res['devices_' + k] = devices
    for k, name in PERIODS:
        res['theta_' + k] = matrix(rs, 'theta_' + name)
        res['devices_' + k] = t['devices_' + name].values.astype(np.int64)
    for k in ['out_share', 'safe_share', 'pi_share', 'trans_share']:
        res[k] = t[k].values
    np.savez(path, **res)


def write_nodal(path):
    x = t.assign(fb_share=t.pi)[NODAL]
    x.to_csv(path, index_label='tract10')


def write_exposure(path):
    x = t.assign(np_away=np.nan)[EXPOSURE]
    x.to_csv(path, index_label='tract10')


def write_bench(path):
    t[BENCH].to_csv(path, index_label='tract10')


def write_bench_old(path):
    # the first version of the benchmark file; its inward column is replaced by the revised benchmark (rev8), which
    # make_figures_rev11.py uses anyway
    pd.DataFrame({'benchmark_calibrated_out': t.gravity_out, 'benchmark_calibrated_in': t.gravity_in,
                  'benchmark_eq12': t.dist}).to_csv(path, index_label='tract10')


def copier(src):
    return lambda path: shutil.copyfile(src, path)


add(os.path.join(AME, 'theta_397.csv'), write_theta)
add(os.path.join(PINGS, 'theta_cpt60.npz'), write_cpt)
add(os.path.join(PINGS, 'pn_combined.npz'), write_pn)
add(os.path.join(PINGS, 'pings_by_local_time.csv'), copier(os.path.join(R, 'data_quality', 'pings_by_local_time.csv')))
add(os.path.join(AN, 'ame', 'inputs', 'nodal_covariates.csv'), write_nodal)
add(os.path.join(AN, 'ame', 'inputs', 'dyadic_covariates.csv.gz'), copier(os.path.join(D, 'tract_pairs.csv.gz')))
add(os.path.join(AN, 'exposure', 'tract_exposure_measures.csv'), write_exposure)
add(os.path.join(AN, 'sensitivity', 'benchmarks_by_tract_rev8.csv'), write_bench)
add(os.path.join(AN, 'sensitivity', 'benchmarks_by_tract.csv'), write_bench_old)
for f in sorted(os.listdir(os.path.join(D, 'acs'))):
    add(os.path.join(PROJ, 'Data', 'acs', f), copier(os.path.join(D, 'acs', f)))
for sub in ['activity_spaces', 'ame', 'diag', 'exposure', 'sensitivity']:
    for root, _, files in os.walk(os.path.join(R, sub)):
        for f in files:
            src = os.path.join(root, f)
            add(os.path.join(AN, os.path.relpath(src, R)), copier(src))
for f in sorted(os.listdir(os.path.join(R, 'ties'))):
    add(os.path.join(PROJ, 'Data', 'Facebook Social Connectedness Index', 'derived', f),
        copier(os.path.join(R, 'ties', f)))

exists = [p for p, _ in jobs if os.path.exists(p)]
if exists and not FORCE:
    sys.exit('Nothing written: %d of the files exist already, e.g. %s. Use --force to overwrite them.'
             % (len(exists), exists[0]))
for path, fn in jobs:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fn(path)
print('Wrote %d files under %s and %s.' % (len(jobs), PROJ, SGD))
print('Set PROJECT_DIR=%s and SAFEGRAPH_DIR=%s for the scripts in code/.'
      % (os.path.abspath(PROJ), os.path.abspath(SGD)))
