"""pn_combine.py - tract-level relational strengths from the shards of pn_weights_from_pings.py.

  python3 pn_combine.py OUTDIR [MIN_HOURS]

Uses the devices with an estimated home in a King County tract and at least MIN_HOURS (default 1) hours of CPT time
(tau = 60 minutes) in the county, the same devices as the main estimates. Writes OUTDIR/pn_combined.npz with
398 x 398 matrices (rows: home tracts, columns: tracts, in the order of kc_tract_raster.json), each the average over
the devices of a home tract of their shares of time:
  theta_cpt     CPT, as in the main estimates (check)
  theta_mid     midpoint allocation of short intervals between tracts (half to each end)
  theta_left    allocation of short intervals between tracts to their first tract
  theta_right   allocation of short intervals between tracts to their second tract
  theta_adj     CPT after the neighbor-consistency adjustment
  theta_p0..3   CPT by period (0 weekday 09-17, 1 weekday 17-22, 2 weekend or holiday 09-22, 3 nights 22-09),
                over the devices with at least MIN_HOURS hours in the period
and per home tract: device counts, the mean share of CPT time outside the county, the mean share of CPT time
whose pings lie farther from a tract boundary than their accuracy radius, and the mean bound on misassigned time.
Only tract-level aggregates are written.
"""
import sys, os, glob, json
import numpy as np
import pandas as pd

out = sys.argv[1]
min_hours = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
geo = meta['geoids']; ng = len(geo)
d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
d = d[d.home_tract.isin(set(geo))]
home = pd.Series(pd.Categorical(d.home_tract, categories=geo).codes, index=d.UniqueIDs.astype(np.int64).values)

names = ['cpt', 'mid', 'left', 'right', 'adj', 'p0', 'p1', 'p2', 'p3']
S = {k: np.zeros((ng, ng)) for k in names}
N = {k: np.zeros(ng) for k in names}
out_share = np.zeros(ng); safe_share = np.zeros(ng); pi_share = np.zeros(ng); trans_share = np.zeros(ng)
tot = {'kc': 0.0, 'out': 0.0, 'trans': 0.0, 'safe': 0.0, 'pisum': 0.0, 'moved': 0, 'pings': 0}
for p in sorted(glob.glob(os.path.join(out, 'pn_shards', '*.npz'))):
    z = np.load(p)
    dev, trc = z['dev'], z['tract'].astype(np.int64)
    same_p = z['same_p'].astype(np.float64)
    same = same_p.sum(1)
    tl, trr = z['tleft'].astype(np.float64), z['tright'].astype(np.float64)
    adj = z['adj'].astype(np.float64)
    tot['moved'] += int(z['n_moved']); tot['pings'] += int(z['n_pings'])
    ud, inv = np.unique(dev, return_inverse=True)
    kc = trc < 398
    kc_sec = np.bincount(inv[kc], weights=same[kc], minlength=ud.size)
    out_sec = np.bincount(inv[~kc], weights=same[~kc], minlength=ud.size)
    h = home.reindex(ud).values
    okd = (kc_sec / 3600 >= min_hours) & ~np.isnan(h)
    h = np.where(np.isnan(h), -1, h).astype(np.int64)
    sel = kc & okd[inv]
    hi, ti = h[inv][sel], trc[sel]
    np.add.at(N['cpt'], h[okd], 1)
    for k, w in (('cpt', same), ('mid', same + 0.5 * (tl + trr)), ('left', same + tl), ('right', same + trr), ('adj', adj)):
        tw = np.bincount(inv[kc], weights=w[kc], minlength=ud.size)
        np.add.at(S[k], (hi, ti), w[sel] / tw[inv][sel])
        if k != 'cpt':
            np.add.at(N[k], h[okd], 1)
    for q in range(4):
        wq = same_p[:, q]
        tq = np.bincount(inv[kc], weights=wq[kc], minlength=ud.size)
        okq = (tq / 3600 >= min_hours) & (h >= 0) & okd
        selq = kc & okq[inv]
        np.add.at(S['p%d' % q], (h[inv][selq], trc[selq]), wq[selq] / tq[inv][selq])
        np.add.at(N['p%d' % q], h[okq], 1)
    # outside time, transitions, boundary safety and the misassignment bound (devices used in the main estimates)
    np.add.at(out_share, h[okd], (out_sec / (kc_sec + out_sec))[okd])
    trans = np.bincount(inv[kc], weights=0.5 * (tl + trr)[kc], minlength=ud.size)
    np.add.at(trans_share, h[okd], (trans / (kc_sec + trans))[okd])
    safe = np.bincount(inv[kc], weights=z['safe'].astype(np.float64)[kc], minlength=ud.size)
    pis = np.bincount(inv[kc], weights=z['pisum'].astype(np.float64)[kc], minlength=ud.size)
    np.add.at(safe_share, h[okd], (safe / kc_sec)[okd])
    np.add.at(pi_share, h[okd], (pis / kc_sec)[okd])
    tot['kc'] += kc_sec[okd].sum(); tot['out'] += out_sec[okd].sum(); tot['trans'] += trans[okd].sum()
    tot['safe'] += safe[okd].sum(); tot['pisum'] += pis[okd].sum()

res = {'geoids': np.array(geo), 'min_hours': min_hours}
for k in names:
    res['theta_' + k] = S[k] / np.maximum(N[k], 1)[:, None]
    res['devices_' + k] = N[k].astype(int)
n0 = np.maximum(N['cpt'], 1)
res['out_share'] = out_share / n0; res['safe_share'] = safe_share / n0; res['pi_share'] = pi_share / n0
res['trans_share'] = trans_share / n0
np.savez(os.path.join(out, 'pn_combined.npz'), **res)
summ = {k: (float(v) if not isinstance(v, int) else v) for k, v in tot.items()}
summ.update({'devices': int(N['cpt'].sum()), 'devices_by_period': {k: int(N[k].sum()) for k in ['p0', 'p1', 'p2', 'p3']},
             'mean_device_out_share': float((out_share.sum()) / N['cpt'].sum()),
             'mean_device_safe_share': float(safe_share.sum() / N['cpt'].sum()),
             'mean_device_pi_bound': float(pi_share.sum() / N['cpt'].sum()),
             'mean_device_trans_share': float(trans_share.sum() / N['cpt'].sum())})
json.dump(summ, open(os.path.join(out, 'pn_combined.json'), 'w'), indent=1)
print(json.dumps(summ, indent=1))
