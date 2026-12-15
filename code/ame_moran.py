"""ame_moran.py - spatial autocorrelation of the tract effects of the network regressions (aggregates only).

Run:  python3 ame_moran.py FITS_DIR PROJECT_DIR OUT_JSON
  FITS_DIR     ~/safegraph2_data/derived/ame/fits (model<k>_tob.rds; theta_397.csv one folder up), outside Dropbox;
               for the paper, the refits in ~/safegraph2_data/derived/diag/ame/fits (run_diag_refits.sh)
  PROJECT_DIR  the project folder (Analysis/ame/inputs/nodal_covariates.csv, Data/tiger/tl_2019_53_tract.zip)
  OUT_JSON     Moran's I of the posterior means of the sender and receiver effects (APM, BPM) of models 4 to 6, raw
               and after removing the mean of each type of tract, with six nearest neighbors (row-standardized,
               centroids of the 2010 tracts) and a permutation p-value (999 permutations).
The network regressions treat the tract effects as independent draws, so positive autocorrelation means that the
effective number of independent tracts is smaller than 397 and that the intervals of the regression are too narrow.
"""
import sys, os, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_rds import read_rds
from robustness_tract import tiger_points


def moran(x, W):
    z = x - x.mean()
    return float(len(x) / W.sum() * (z @ W @ z) / (z @ z))


def main(fits, proj, out_json):
    tp = os.path.join(fits, '..', 'theta_397.csv')
    if not os.path.exists(tp):      # the refits of run_diag_refits.sh: the matrix stays in derived/ame
        tp = os.path.join(os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data')), 'derived',
                          'ame', 'theta_397.csv')
    ids = pd.read_csv(tp, dtype=str, usecols=[0]).iloc[:, 0].tolist()
    nod = pd.read_csv(os.path.join(proj, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'),
                      dtype={'tract10': str}).set_index('tract10').loc[ids]
    typ = nod.group.values
    pts = tiger_points(os.path.join(proj, 'Data', 'tiger', 'tl_2019_53_tract.zip')).loc[ids]
    lat = np.radians(pts.lat.values); lon = np.radians(pts.lon.values)
    x = np.cos(lat) * np.cos(lon); y = np.cos(lat) * np.sin(lon); zz = np.sin(lat)
    P = np.column_stack([x, y, zz]); D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    n = len(ids); W = np.zeros((n, n))
    for i in range(n):
        nb = np.argsort(D[i])[1:7]; W[i, nb] = 1 / 6
    rng = np.random.default_rng(11)
    R = {}
    for k in (4, 5, 6):
        p = os.path.join(fits, 'model%d_tob.rds' % k)
        if not os.path.exists(p):
            continue
        fit = read_rds(p)
        for lab in ('APM', 'BPM'):
            v = np.asarray(fit[lab].data, float).ravel()
            if v.size != n:
                continue
            dm = v - pd.Series(v).groupby(typ).transform('mean').values
            for name, s in (('raw', v), ('within_type', dm)):
                I = moran(s, W)
                perm = np.array([moran(rng.permutation(s), W) for _ in range(999)])
                R['model%d_%s_%s' % (k, lab, name)] = dict(I=I, p=float((1 + (perm >= I).sum()) / 1000),
                                                          perm_mean=float(perm.mean()), perm_sd=float(perm.std()))
    json.dump(R, open(out_json, 'w'), indent=1)
    print(json.dumps(R, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:4])
