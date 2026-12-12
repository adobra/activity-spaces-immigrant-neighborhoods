"""cpt_pilot.py - pilot: how gaps between pings affect the time-based activity distributions of the SafeGraph devices.

Compares the current allocation of time to tracts (runs of consecutive pings in the same tract, any interval length)
with the conservative proportional-time (CPT) estimator of Dong, Chen and Dobra (2020) used in the HIV exposure paper:
time between two consecutive pings counts toward a tract only if both pings are in that tract and the interval is not
a gap (longer than a threshold tau). Pings outside King County are kept in the sequence (they end runs), which the
current processing does not do.

  python3 cpt_pilot.py OUTDIR PING_DIR FILE_NUMBERS...      (OUTDIR as in theta_from_pings.py)
"""
import sys, os, json, time
import numpy as np
import pandas as pd

RES = 0.0005
TAUS = [10 * 60, 30 * 60, 60 * 60, 2 * 3600, 6 * 3600, None]           # None: no gap threshold


def main(out, ping_dir, nums):
    d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
    geo = {g: i for i, g in enumerate(meta['geoids'])}
    d = d[d.home_tract.isin(geo)]
    home = dict(zip(d.UniqueIDs.astype(np.int64), d.home_tract.map(geo).astype(int)))
    uid = np.array(list(home.keys()), np.int64)
    keep = np.zeros(int(uid.max()) + 1, bool); keep[uid] = True
    ras = np.load(os.path.join(out, 'kc_tract_raster.npy'))
    res = {str(t): [] for t in TAUS}; curr = []; ivals = []; ival_same = []
    t0 = time.time()
    for k in nums:
        ids, ts, tr = [], [], []
        for ch in pd.read_csv(os.path.join(ping_dir, '%d.csv.gz' % k), usecols=['UniqueIDs', 'latitude', 'longitude', 'utc_timestamp'],
                              chunksize=4_000_000, dtype={'UniqueIDs': np.int64, 'latitude': np.float64,
                                                          'longitude': np.float64, 'utc_timestamp': np.int64}):
            u = ch.UniqueIDs.values
            m = (u < keep.size) & keep[np.minimum(u, keep.size - 1)]
            lat, lon = ch.latitude.values[m], ch.longitude.values[m]
            c = np.floor((lon - meta['xmin']) / RES).astype(np.int64); r = np.floor((lat - meta['ymin']) / RES).astype(np.int64)
            ok = (c >= 0) & (c < ras.shape[1]) & (r >= 0) & (r < ras.shape[0])
            t = np.full(lat.size, -1, np.int16); t[ok] = ras[r[ok], c[ok]]          # -1: outside King County
            ids.append(u[m]); ts.append(ch.utc_timestamp.values[m]); tr.append(t)
        ids, ts, tr = np.concatenate(ids), np.concatenate(ts), np.concatenate(tr)
        o = np.lexsort((ts, ids)); ids, ts, tr = ids[o], ts[o], tr[o]
        dup = np.r_[False, (ids[1:] == ids[:-1]) & (ts[1:] == ts[:-1])]
        ids, ts, tr = ids[~dup], ts[~dup], tr[~dup]
        same_dev = ids[1:] == ids[:-1]
        dt = (ts[1:] - ts[:-1]).astype(np.int64)
        same_tr = same_dev & (tr[1:] == tr[:-1]) & (tr[1:] >= 0)
        ivals.append(dt[same_dev]); ival_same.append(dt[same_tr])
        dev = ids[1:]; trc = tr[1:]
        for tau in TAUS:
            sel = same_tr if tau is None else same_tr & (dt <= tau)
            key = dev[sel] * 1000 + trc[sel]
            uk, inv = np.unique(key, return_inverse=True)
            sec = np.bincount(inv, weights=dt[sel])
            res[str(tau)].append(pd.DataFrame({'dev': uk // 1000, 'tract': uk % 1000, 'sec': sec}))
        # the current processing: pings outside King County are dropped before forming runs
        kc = tr >= 0
        i2, t2, r2 = ids[kc], ts[kc], tr[kc]
        s2 = (i2[1:] == i2[:-1]) & (r2[1:] == r2[:-1])
        d2 = (t2[1:] - t2[:-1]).astype(np.int64)
        key = i2[1:][s2] * 1000 + r2[1:][s2]
        uk, inv = np.unique(key, return_inverse=True)
        curr.append(pd.DataFrame({'dev': uk // 1000, 'tract': uk % 1000, 'sec': np.bincount(inv, weights=d2[s2])}))
        print('file %d: %d pings of %d devices, %.0f s' % (k, ids.size, np.unique(ids).size, time.time() - t0), flush=True)

    iv = np.concatenate(ivals); ivs = np.concatenate(ival_same)
    print('\nIntervals between consecutive pings of a device (all pings in Washington): n = %d' % iv.size)
    q = np.percentile(iv, [10, 25, 50, 75, 90, 95, 99]) / 60
    print('  percentiles 10/25/50/75/90/95/99 (minutes): ' + ', '.join('%.1f' % x for x in q))
    for lim in (5, 15, 30, 60, 120, 360, 1440):
        print('  share of intervals > %4d min: %5.1f%%   share of same-tract time in such intervals: %5.1f%%' % (
            lim, 100 * np.mean(iv > lim * 60), 100 * ivs[ivs > lim * 60].sum() / ivs.sum()))
    hist = np.histogram(np.minimum(iv, 3 * 3600) / 60, bins=np.arange(0, 181, 2))[0]
    np.save(os.path.join(out, 'pilot_interval_hist.npy'), hist)

    def summarize(frames, label):
        D = pd.concat(frames); D = D[D.sec > 0]
        tot = D.groupby('dev').sec.transform('sum'); D['mu'] = D.sec / tot
        D['home'] = D.dev.map(home)
        h = D[D.tract == D.home].groupby('dev').mu.sum().reindex(D.dev.unique(), fill_value=0)
        n_tr = D.groupby('dev').tract.nunique()
        hours = D.groupby('dev').sec.sum() / 3600
        print('  %-26s devices %6d | median hours %7.1f | mean share at home tract %.3f | median tracts %4.0f' % (
            label, D.dev.nunique(), hours.median(), h.mean(), n_tr.median()))
        return D

    print('\nPer-device activity distributions over King County tracts:')
    base = summarize(curr, 'current (no gap rule)')
    outs = {}
    for tau in TAUS:
        outs[tau] = summarize(res[str(tau)], 'CPT, gaps > %s' % ('none' if tau is None else '%d min' % (tau // 60)))
    for tau in (30 * 60, 2 * 3600):
        D = outs[tau]; hrs = D.groupby('dev').sec.sum() / 3600
        print('\nCPT, gaps > %d min: gap-free hours per device, percentiles 10/25/50/75/90: %s' % (
            tau // 60, ', '.join('%.2f' % x for x in np.percentile(hrs, [10, 25, 50, 75, 90]))))
        print('  share of devices with at least 0.5 / 1 / 2 / 5 / 10 hours: %s' % ', '.join(
            '%.0f%%' % (100 * np.mean(hrs >= h)) for h in (0.5, 1, 2, 5, 10)))
        D = D.sort_values(['dev', 'mu'], ascending=[True, False]).copy()
        D['cum'] = D.groupby('dev').mu.cumsum()
        for g in (0.5, 0.8, 0.95):
            # number of tracts needed to reach g of the time (smallest set: tracts in decreasing order of time)
            n = D.assign(need=(D.cum - D.mu) < g - 1e-12).groupby('dev').need.sum()
            print('  tracts in the level-%d activity space: median %.0f, mean %.2f, 90th percentile %.0f' % (
                100 * g, n.median(), n.mean(), np.percentile(n, 90)))
        top = D.groupby('dev').head(1)
        print('  tract with most time = SafeGraph home tract for %.0f%% of devices' % (100 * np.mean(top.tract.values == top.home.values)))
    # tract-pair relational strength from the pilot devices, current versus CPT with 30 minutes
    def theta(D):
        D = D.copy(); D['j'] = D.home
        th = D.groupby(['j', 'tract']).mu.sum()
        n = D.groupby('j').dev.nunique()
        return th / n.reindex(th.index.get_level_values(0)).values
    a, b = theta(base), theta(outs[30 * 60])
    j = a.index.union(b.index)
    a, b = a.reindex(j, fill_value=0), b.reindex(j, fill_value=0)
    off = a.index.get_level_values(0) != a.index.get_level_values(1)
    print('\nTract-pair relational strengths of the pilot devices, current vs CPT (30 min): correlation %.3f, '
          'away-from-home pairs %.3f, log scale (pairs > 0 in both) %.3f' % (
              np.corrcoef(a, b)[0, 1], np.corrcoef(a[off], b[off])[0, 1],
              np.corrcoef(np.log(a[(a > 0) & (b > 0)]), np.log(b[(a > 0) & (b > 0)]))[0, 1]))
    print('mean share of time in the home tract: current %.3f, CPT 30 min %.3f' % (
        a[~off].groupby(level=0).sum().mean(), b[~off].groupby(level=0).sum().mean()))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3:]])
