"""review5_benchmarks.py - full-data values of the gravity benchmarks with commuting, with racial and ethnic dissimilarity,
with both, and with a decline with distance by density tercile of the origin (S2 Table B). Run: python3 review5_benchmarks.py"""
import os
PROJECT = os.environ.get('R5_PROJECT', os.environ.get('PROJECT_DIR', os.getcwd()))
INP = os.environ.get('R5_INPUTS', os.path.join(PROJECT, 'Analysis', 'sensitivity', 'review5', 'inputs'))
SG = os.environ.get('SG_DATA', os.environ.get('SAFEGRAPH_DIR', os.path.expanduser('~/safegraph2_data')))
import sys, numpy as np, pandas as pd
sys.argv = ['x', '1', '1', '1', '/dev/null']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'review5_periods_boot.py')).read().split("if __name__ == '__main__':")[0])
dyr = pd.read_csv(INP + '/dyads_review5.csv.gz', dtype={'home_tract10': str, 'dest_tract10': str})
def pm(v):
    M = np.zeros((n, n)); M[oi, di] = v; return M
def zd(M):
    v = M[offd]; Z = (M - v.mean()) / v.std(ddof=1); Z[~offd] = 0; return Z
COMM = zd(np.log1p(pm(dyr.commuters.values)))
RACE = zd(pm(dyr.race_diss.values))
dens = np.log(trk.density.values)
terc = np.digitize(dens, np.quantile(dens, [1/3, 2/3]), right=True)  # 0,1,2
DEC = [NS[j] * (terc == t)[:, None] for t in range(3) for j in range(4)]
idx = np.arange(n); mask = offd
OUTJ = {}
o = OBS['all']
t = typ
def summarize(Xlist, name):
    X = np.stack(Xlist) * mask
    b = fit_oneway(AW['all'] * mask, X, mask)
    Eta = np.where(offd, sum(c * M for c, M in zip(b, Xlist)), -np.inf)
    Eta = Eta - Eta.max(1, keepdims=True); Q = np.exp(Eta); Eb = (Q / Q.sum(1, keepdims=True)) @ pi
    g = gap(Eb, idx); go = gap(o, idx)
    means = [100 * Eb[t == k].mean() for k in 'EMN']
    dep = [100 * (o - Eb)[t == k].mean() for k in 'EMN']
    OUTJ[name] = dict(E=means[0], M=means[1], N=means[2], EN=means[0] - means[2], gap=g, excess=go - g,
                      larger=100 * (go / g - 1), depE=dep[0], depM=dep[1], depN=dep[2])
summarize(GRAV_X, 'grav')
summarize(GRAV_X + [COMM], 'comm')
summarize(GRAV_X + [RACE], 'race')
summarize(GRAV_X + [COMM, RACE], 'commrace')
summarize(DEC + [LPOP, LJOBS], 'decay')
print('observed means', [round(100 * o[t == k].mean(), 2) for k in 'EMN'])

import json
json.dump(OUTJ, open(os.path.join(PROJECT, 'Analysis', 'sensitivity', 'review5', 'newbench.json'), 'w'), indent=1)
print(json.dumps(OUTJ, indent=0)[:800])
