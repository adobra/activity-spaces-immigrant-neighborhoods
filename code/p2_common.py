"""p2_common.py - shared inputs for the further analyses (tract-level and tract-pair aggregates only)."""
import os
import sys

import numpy as np
import pandas as pd

# Folders, from environment variables (see the README):
#   PROJECT_DIR    project folder: Data/ (public inputs) and Analysis/ (outputs of the other scripts);
#                  default: the working directory
#   SAFEGRAPH_DIR  SafeGraph-derived aggregates (derived/ame/theta_397.csv,
#                  derived/safegraph_pings/pn_combined.npz); default: ~/safegraph2_data
#   OUT_DIR        results of the further analyses; default: PROJECT_DIR/Analysis/sensitivity/further_analyses
U = os.environ.get('PROJECT_DIR', os.getcwd())
SG = os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data'))
PROJ = U
OUT = os.environ.get('OUT_DIR', os.path.join(U, 'Analysis', 'sensitivity', 'further_analyses'))
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ppml_gravity import ppml_fe, dyad_robust          # noqa: E402
from robustness_tract import ns_basis                   # noqa: E402


def load():
    T = pd.read_csv(SG + '/derived/ame/theta_397.csv', dtype={'home_tract10': str}).set_index('home_tract10')
    T.columns = T.columns.astype(str)
    ids = list(T.index)
    n = len(ids)
    Th = T.values / T.values.sum(1, keepdims=True)
    nod = pd.read_csv(PROJ + '/Analysis/ame/inputs/nodal_covariates.csv', dtype={'tract10': str}).set_index('tract10').loc[ids]
    ex = pd.read_csv(PROJ + '/Analysis/exposure/tract_exposure_measures.csv', dtype={'tract10': str}).set_index('tract10').loc[ids]
    bm = pd.read_csv(PROJ + '/Analysis/sensitivity/benchmarks_by_tract_rev8.csv', dtype={'tract10': str}).set_index('tract10').loc[ids]
    dy = pd.read_csv(U + '/Analysis/ame/inputs/dyadic_covariates.csv.gz', dtype={'home_tract10': str, 'dest_tract10': str})
    pos = {g: i for i, g in enumerate(ids)}
    D = np.full((n, n), np.nan)
    C = np.zeros((n, n))
    oi = dy.home_tract10.map(pos)
    di = dy.dest_tract10.map(pos)
    ok = oi.notna() & di.notna()
    D[oi[ok].astype(int), di[ok].astype(int)] = dy.dist_km[ok]
    C[oi[ok].astype(int), di[ok].astype(int)] = dy.commuters[ok]
    o, d = np.nonzero(~np.eye(n, dtype=bool))
    typ = nod.group.map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    return dict(ids=ids, n=n, Th=Th, nod=nod, ex=ex, bm=bm, D=D, C=C, o=o, d=d, typ=typ,
                pi=ex.pi.values, pop=ex['pop'].values.astype(float), fb=ex.fb.values.astype(float))


def county_gap(E, fb, pop):
    nb = pop - fb
    return 100 * ((fb * E).sum() / fb.sum() - (nb * E).sum() / nb.sum())


def ipf(W0, R, Cm, o, d, n, maxit=5000, tol=1e-12):
    """Scale off-diagonal flows W0 (given on the pairs o, d) to row sums R and column sums Cm."""
    a = np.ones(n)
    b = np.ones(n)
    for _ in range(maxit):
        rs = np.bincount(o, weights=W0 * a[o] * b[d], minlength=n)
        a *= np.where(rs > 0, R / rs, 1)
        cs = np.bincount(d, weights=W0 * a[o] * b[d], minlength=n)
        b *= np.where(cs > 0, Cm / cs, 1)
        if np.abs(np.bincount(o, weights=W0 * a[o] * b[d], minlength=n) - R).max() < tol:
            break
    return W0 * a[o] * b[d]
