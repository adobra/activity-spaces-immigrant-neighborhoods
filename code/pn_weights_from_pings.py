"""pn_weights_from_pings.py - alternative allocations of the time between pings for the SafeGraph
devices, and the CPT time by period of the day and week.

The main estimates use the conservative proportional-time (CPT) rule: the time between two consecutive pings
counts toward a tract only if both pings are in that tract and the interval is no longer than tau = 60 minutes.
This script reads the same ping files with the same filters (accuracy worse than 100 m, repeated time stamps,
isolated spikes above 50 m/s) and keeps, for every device and King County tract:

  same_p[4]  CPT seconds (tau = 60) by period of the interval's start, in Pacific time:
             0 weekday 09-17, 1 weekday 17-22, 2 weekend or holiday 09-22, 3 any day 22-09
  tleft      seconds of short intervals (<= tau) between two different places in which the tract is the first place
  tright     seconds of short intervals between two different places in which the tract is the second place
             (midpoint weights give half of every short interval to each end:
              same + (tleft + tright)/2; left and right allocation give same + tleft and same + tright)
  safe       CPT seconds of intervals whose two pings are both farther from a tract boundary than their
             reported accuracy radius
  pisum      sum over CPT intervals of seconds x min(1, pi_m + pi_m+1), where pi = 0.32 ** ((d / r) ** 2) bounds the
             probability that a ping is placed in the wrong tract under a circular Gaussian error whose 68% radius is
             the reported accuracy r, and d is the distance from the ping's raster cell to the nearest tract boundary
  adj        CPT seconds after the neighbor-consistency adjustment: a single ping whose two
             neighbors (each within tau) lie in the same other tract, and which lies within its accuracy radius
             of a tract boundary, is moved to its neighbors' tract

Tract code 398 collects CPT time outside King County (intervals whose two pings are both outside the county).

  python3 pn_weights_from_pings.py shards OUTDIR PING_DIR N [WORKERS]   next N ping files -> OUTDIR/pn_shards/<k>.npz
OUTDIR is the output folder of theta_from_pings.py (kc_devices.csv, kc_tract_raster.npy/json) and must also hold
kc_tract_boundary_dist.npy (meters from each raster cell to the nearest tract boundary).
"""
import sys, os, glob, json, time
import numpy as np
import pandas as pd

RES = 0.0005
TAU = 60 * 60
ACC_MAX, SPEED_MAX = 100.0, 50.0
KX = np.cos(np.radians(47.43)) * 111.32 * 1000      # meters per degree of longitude
KY = 110.57 * 1000                                   # meters per degree of latitude
OUT_CODE = 398
# DST ended 2018-11-04 09:00 UTC (2 a.m. PDT); afterwards Pacific time is UTC-8 through the end of the data
DST_END = 1541322000
HOLIDAYS = ['2018-11-22', '2018-11-23', '2018-12-24', '2018-12-25', '2018-12-31', '2019-01-01', '2019-01-21']
HOLIDAY_DAYS = np.array([np.datetime64(d, 'D').astype(np.int64) for d in HOLIDAYS])


def periods(ts):
    off = np.where(ts < DST_END, -7 * 3600, -8 * 3600)
    loc = ts + off
    day = loc // 86400
    hr = (loc % 86400) // 3600
    wd = (day + 3) % 7                                # 1970-01-01 was a Thursday; Monday = 0
    hol = np.isin(day, HOLIDAY_DAYS)
    workday = (wd < 5) & ~hol
    p = np.full(ts.size, 3, np.int8)
    p[workday & (hr >= 9) & (hr < 17)] = 0
    p[workday & (hr >= 17) & (hr < 22)] = 1
    p[~workday & (hr >= 9) & (hr < 22)] = 2
    return p


def process(path, out, keep, meta, ras, dist):
    t0 = time.time()
    cols = ['UniqueIDs', 'latitude', 'longitude', 'horizontal_accuracy', 'utc_timestamp']
    ids, ts, la, lo, ac = [], [], [], [], []
    for ch in pd.read_csv(path, usecols=cols, chunksize=4_000_000,
                          dtype={'UniqueIDs': np.int64, 'latitude': np.float64, 'longitude': np.float64,
                                 'horizontal_accuracy': np.float32, 'utc_timestamp': np.int64}):
        u = ch.UniqueIDs.values
        m = (u < keep.size) & keep[np.minimum(u, keep.size - 1)]
        acc = ch.horizontal_accuracy.values
        good = m & ~(acc > ACC_MAX)
        ids.append(u[good]); ts.append(ch.utc_timestamp.values[good])
        la.append(ch.latitude.values[good]); lo.append(ch.longitude.values[good]); ac.append(acc[good])
    ids, ts, la, lo, ac = (np.concatenate(a) for a in (ids, ts, la, lo, ac))
    o = np.lexsort((ts, ids)); ids, ts, la, lo, ac = ids[o], ts[o], la[o], lo[o], ac[o]
    dup = np.r_[False, (ids[1:] == ids[:-1]) & (ts[1:] == ts[:-1])]
    ids, ts, la, lo, ac = ids[~dup], ts[~dup], la[~dup], lo[~dup], ac[~dup]
    same = ids[1:] == ids[:-1]
    dd = np.hypot((lo[1:] - lo[:-1]) * KX, (la[1:] - la[:-1]) * KY)
    spd = dd / np.maximum(ts[1:] - ts[:-1], 1)
    fast = same & (spd > SPEED_MAX)
    spike = np.zeros(ids.size, bool); spike[1:-1] = fast[:-1] & fast[1:]
    ids, ts, la, lo, ac = ids[~spike], ts[~spike], la[~spike], lo[~spike], ac[~spike]
    c = np.floor((lo - meta['xmin']) / RES).astype(np.int64); r = np.floor((la - meta['ymin']) / RES).astype(np.int64)
    ok = (c >= 0) & (c < ras.shape[1]) & (r >= 0) & (r < ras.shape[0])
    tr = np.full(ids.size, -1, np.int64); tr[ok] = ras[r[ok], c[ok]]
    dB = np.zeros(ids.size, np.float32); dB[ok] = dist[r[ok], c[ok]]
    acc = np.maximum(ac.astype(np.float32), 1.0)
    pi = np.where(tr >= 0, np.power(0.32, (dB / acc) ** 2), 0.0)
    near = (tr >= 0) & (dB <= acc)
    code = np.where(tr >= 0, tr, OUT_CODE)
    same = ids[1:] == ids[:-1]
    dt = (ts[1:] - ts[:-1]).astype(np.int64)
    short = same & (dt <= TAU)
    a, b = code[:-1], code[1:]
    dev = ids[1:]
    per = periods(ts[:-1])
    st = short & (a == b)
    trn = short & (a != b)
    # neighbor-consistency adjustment
    code2 = code.copy()
    mid = np.zeros(ids.size, bool)
    mid[1:-1] = short[:-1] & short[1:] & (code[:-2] == code[2:]) & (code[1:-1] != code[:-2]) & near[1:-1] & (code[:-2] != OUT_CODE)
    code2[1:-1][mid[1:-1]] = code[:-2][mid[1:-1]]
    a2, b2 = code2[:-1], code2[1:]
    st2 = short & (a2 == b2)
    safe = st & (dB[:-1] > acc[:-1]) & (dB[1:] > acc[1:])
    pis = np.minimum(1.0, pi[:-1] + pi[1:])
    # accumulate on (device, tract) keys
    K = 1000
    keys = [dev[st] * K + a[st], dev[trn] * K + a[trn], dev[trn] * K + b[trn], dev[st2] * K + a2[st2]]
    uk = np.unique(np.concatenate(keys))
    idx = lambda k: np.searchsorted(uk, k)
    n = uk.size
    same_p = np.zeros((n, 4), np.float64)
    i0 = idx(keys[0])
    for q in range(4):
        mq = per[st] == q
        same_p[:, q] = np.bincount(i0[mq], weights=dt[st][mq], minlength=n)
    tleft = np.bincount(idx(keys[1]), weights=dt[trn], minlength=n)
    tright = np.bincount(idx(keys[2]), weights=dt[trn], minlength=n)
    safe_s = np.bincount(i0, weights=(dt[st] * safe[st]), minlength=n)
    pisum = np.bincount(i0, weights=(dt[st] * pis[st]), minlength=n)
    adj = np.bincount(idx(keys[3]), weights=dt[st2], minlength=n)
    name = os.path.basename(path).split('.')[0]
    np.savez_compressed(os.path.join(out, 'pn_shards', name + '.npz'),
                        dev=uk // K, tract=(uk % K).astype(np.int16),
                        same_p=same_p.round().astype(np.uint32), tleft=tleft.round().astype(np.uint32),
                        tright=tright.round().astype(np.uint32), safe=safe_s.round().astype(np.uint32),
                        pisum=pisum.astype(np.float32), adj=adj.round().astype(np.uint32),
                        n_moved=np.array(int(mid.sum())), n_pings=np.array(int(ids.size)))
    return '%s: %d pings, %d device-place pairs, %d pings moved by the adjustment, %.0f s' % (
        name, ids.size, n, int(mid.sum()), time.time() - t0)


def _one(p):
    return process(p, *_args)


def run(out, ping_dir, n, workers=3):
    import multiprocessing as mp
    os.makedirs(os.path.join(out, 'pn_shards'), exist_ok=True)
    d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
    d = d[d.home_tract.isin(set(meta['geoids']))]
    uid = d.UniqueIDs.astype(np.int64).values
    keep = np.zeros(int(uid.max()) + 1, bool); keep[uid] = True
    files = sorted(glob.glob(os.path.join(ping_dir, '[0-9]*.csv.gz')), key=lambda p: int(os.path.basename(p).split('.')[0]))
    done = lambda p: os.path.exists(os.path.join(out, 'pn_shards', os.path.basename(p).split('.')[0] + '.npz'))
    todo = [p for p in files if not done(p)][:n]
    ras = np.load(os.path.join(out, 'kc_tract_raster.npy'))
    dist = np.load(os.path.join(out, 'kc_tract_boundary_dist.npy')).astype(np.float32)
    global _args
    _args = (out, keep, meta, ras, dist)
    if workers <= 1:
        for p in todo:
            print(_one(p), flush=True)
    else:
        with mp.Pool(workers) as pool:
            for msg in pool.imap_unordered(_one, todo):
                print(msg, flush=True)
    print('files: %d | still to do: %d' % (len(files), len([p for p in files if not done(p)])), flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'shards':
        run(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 3)
    else:
        raise SystemExit(__doc__)
