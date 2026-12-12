"""cpt_from_pings.py - time-based activity distributions of the SafeGraph devices with the conservative
proportional-time (CPT) estimator of Dong, Chen and Dobra (2020), as in the HIV exposure paper (Wu et al.).

For every device with a home in King County (kc_devices.csv from theta_from_pings.py), all its pings in Washington are
put in time order. Pings with a horizontal accuracy worse than 100 m, repeated time stamps and isolated spikes (a ping
reached from the previous one and left toward the next one at more than 50 m/s) are dropped. The interval between two
consecutive pings is a gap when it is longer than a threshold tau. The time of an interval that is not a gap counts
toward a tract (or a 250 m grid cell) only if both pings are in it; intervals that move between tracts or cells, and
gaps, are discarded. Pings outside King County stay in the sequence, so a trip out of the county ends a run.

  python3 cpt_from_pings.py shards  OUTDIR PING_DIR N [WORKERS]   next N ping files -> OUTDIR/cpt_shards/<k>.npz
  python3 cpt_from_pings.py combine OUTDIR TAU_MINUTES [MIN_HOURS] relational strengths for one threshold
OUTDIR is the output folder of theta_from_pings.py (kc_devices.csv, kc_tract_raster.npy/json).

Each shard holds, for the candidate thresholds TAU_TRACT and TAU_GRID (minutes; 0 means no gap rule), the gap-free
seconds of every device in every King County tract and in every (250 m cell, tract) piece, histograms of the
intervals by whether the two pings are in the same tract, and counts of the pings dropped by each filter.
The combine step writes OUTDIR/theta_cpt<tau>.npz with the average over residents of the devices' activity
distributions over tracts (devices with at least MIN_HOURS gap-free hours, default 1) and the pooled version.
"""
import sys, os, glob, json, time
import numpy as np
import pandas as pd

RES = 0.0005
TAU_TRACT = [5, 10, 15, 20, 30, 45, 60, 90, 120, 180, 240, 360, 0]       # minutes; 0 = no gap rule
TAU_GRID = [10, 15, 20, 30, 45, 60, 90, 120]
ACC_MAX, SPEED_MAX = 100.0, 50.0                                          # meters, meters per second
CELL_KM = 0.25
LON0, LAT0, LON1, LAT1 = -122.56, 47.07, -121.04, 47.79
KX = np.cos(np.radians(47.43)) * 111.32 / CELL_KM; KY = 110.57 / CELL_KM
NX = int(np.ceil((LON1 - LON0) * KX)); NY = int(np.ceil((LAT1 - LAT0) * KY))
BINS = np.arange(0, 6.85, 0.05)                                           # log10 seconds, 1 s to about 80 days


def cell_of(lon, lat):
    ix = np.floor((lon - LON0) * KX).astype(np.int64); iy = np.floor((lat - LAT0) * KY).astype(np.int64)
    ok = (ix >= 0) & (ix < NX) & (iy >= 0) & (iy < NY)
    return np.where(ok, iy * NX + ix, -1)


def process(path, out, keep, meta, ras):
    t0 = time.time()
    cols = ['UniqueIDs', 'latitude', 'longitude', 'horizontal_accuracy', 'utc_timestamp']
    ids, ts, la, lo = [], [], [], []
    n_read = n_dev = n_acc = 0
    for ch in pd.read_csv(path, usecols=cols, chunksize=4_000_000,
                          dtype={'UniqueIDs': np.int64, 'latitude': np.float64, 'longitude': np.float64,
                                 'horizontal_accuracy': np.float64, 'utc_timestamp': np.int64}):
        n_read += len(ch)
        u = ch.UniqueIDs.values
        m = (u < keep.size) & keep[np.minimum(u, keep.size - 1)]
        n_dev += int(m.sum())
        acc = ch.horizontal_accuracy.values
        good = m & ~(acc > ACC_MAX)
        n_acc += int((m & (acc > ACC_MAX)).sum())
        ids.append(u[good]); ts.append(ch.utc_timestamp.values[good])
        la.append(ch.latitude.values[good]); lo.append(ch.longitude.values[good])
    ids, ts, la, lo = (np.concatenate(a) for a in (ids, ts, la, lo))
    o = np.lexsort((ts, ids)); ids, ts, la, lo = ids[o], ts[o], la[o], lo[o]
    dup = np.r_[False, (ids[1:] == ids[:-1]) & (ts[1:] == ts[:-1])]
    n_dup = int(dup.sum())
    ids, ts, la, lo = ids[~dup], ts[~dup], la[~dup], lo[~dup]
    # isolated spikes: implausible speed both into and out of a ping (one pass)
    same = ids[1:] == ids[:-1]
    dist = np.hypot((lo[1:] - lo[:-1]) * KX * CELL_KM * 1000, (la[1:] - la[:-1]) * KY * CELL_KM * 1000)
    spd = dist / np.maximum(ts[1:] - ts[:-1], 1)
    fast = same & (spd > SPEED_MAX)
    spike = np.zeros(ids.size, bool); spike[1:-1] = fast[:-1] & fast[1:]
    n_spike = int(spike.sum())
    ids, ts, la, lo = ids[~spike], ts[~spike], la[~spike], lo[~spike]
    # tract (King County raster; -1 outside) and 250 m cell of each ping
    c = np.floor((lo - meta['xmin']) / RES).astype(np.int64); r = np.floor((la - meta['ymin']) / RES).astype(np.int64)
    ok = (c >= 0) & (c < ras.shape[1]) & (r >= 0) & (r < ras.shape[0])
    tr = np.full(ids.size, -1, np.int64); tr[ok] = ras[r[ok], c[ok]]
    cell = cell_of(lo, la)
    same = ids[1:] == ids[:-1]
    dt = (ts[1:] - ts[:-1]).astype(np.int64)
    in_kc = tr[1:] >= 0
    same_tr = same & in_kc & (tr[1:] == tr[:-1])
    same_cell = same_tr & (cell[1:] == cell[:-1]) & (cell[1:] >= 0)
    lg = np.log10(np.maximum(dt[same], 1))
    st = same_tr[same]
    h_same = np.histogram(lg[st], BINS)[0]
    h_diff = np.histogram(lg[~st], BINS)[0]
    # tract level
    dev = ids[1:]
    key = dev[same_tr] * 1000 + tr[1:][same_tr]
    d = dt[same_tr]
    uk, inv = np.unique(key, return_inverse=True)
    t_sec = np.zeros((uk.size, len(TAU_TRACT)), np.uint32)
    for q, tau in enumerate(TAU_TRACT):
        w = d if tau == 0 else d * (d <= tau * 60)
        t_sec[:, q] = np.bincount(inv, weights=w, minlength=uk.size).round().astype(np.uint32)
    # grid level: (cell, tract) pieces
    gk = (dev[same_cell] * 200_000 + cell[1:][same_cell]) * 1000 + tr[1:][same_cell]
    gd = dt[same_cell]
    gu, ginv = np.unique(gk, return_inverse=True)
    g_sec = np.zeros((gu.size, len(TAU_GRID)), np.uint32)
    for q, tau in enumerate(TAU_GRID):
        g_sec[:, q] = np.bincount(ginv, weights=gd * (gd <= tau * 60), minlength=gu.size).round().astype(np.uint32)
    keep_g = g_sec.max(axis=1) > 0
    gu, g_sec = gu[keep_g], g_sec[keep_g]
    keep_t = t_sec.max(axis=1) > 0
    uk, t_sec = uk[keep_t], t_sec[keep_t]
    npings = np.unique(ids, return_counts=True)
    name = os.path.basename(path).split('.')[0]
    np.savez_compressed(os.path.join(out, 'cpt_shards', name + '.npz'),
                        t_dev=uk // 1000, t_tract=(uk % 1000).astype(np.int16), t_sec=t_sec,
                        g_dev=gu // 200_000_000, g_cell=((gu // 1000) % 200_000).astype(np.int32),
                        g_tract=(gu % 1000).astype(np.int16), g_sec=g_sec,
                        h_same=h_same, h_diff=h_diff, p_dev=npings[0], p_n=npings[1],
                        counts=np.array([n_read, n_dev, n_acc, n_dup, n_spike, ids.size]))
    return '%s: %d device pings, %d dropped (accuracy %d, repeated %d, spikes %d), %d device-tract pairs, %.0f s' % (
        name, n_dev, n_acc + n_dup + n_spike, n_acc, n_dup, n_spike, uk.size, time.time() - t0)


def _one(p):
    return process(p, *_args)


def run(out, ping_dir, n, workers=4):
    import multiprocessing as mp
    os.makedirs(os.path.join(out, 'cpt_shards'), exist_ok=True)
    d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
    d = d[d.home_tract.isin(set(meta['geoids']))]
    uid = d.UniqueIDs.astype(np.int64).values
    keep = np.zeros(int(uid.max()) + 1, bool); keep[uid] = True
    files = sorted(glob.glob(os.path.join(ping_dir, '[0-9]*.csv.gz')), key=lambda p: int(os.path.basename(p).split('.')[0]))
    done = lambda p: os.path.exists(os.path.join(out, 'cpt_shards', os.path.basename(p).split('.')[0] + '.npz'))
    todo = [p for p in files if not done(p)][:n]
    ras = np.load(os.path.join(out, 'kc_tract_raster.npy'))
    global _args
    _args = (out, keep, meta, ras)
    with mp.Pool(workers) as pool:
        for msg in pool.imap_unordered(_one, todo):
            print(msg, flush=True)
    print('files: %d | still to do: %d' % (len(files), len([p for p in files if not done(p)])), flush=True)


def combine(out, tau, min_hours=1.0):
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
    geo = meta['geoids']; ng = len(geo)
    d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
    d = d[d.home_tract.isin(set(geo))]
    home = pd.Series(pd.Categorical(d.home_tract, categories=geo).codes, index=d.UniqueIDs.astype(np.int64).values)
    q = TAU_TRACT.index(tau)
    S = num = None
    theta_sum = np.zeros((ng, ng)); pooled = np.zeros((ng, ng)); ndev = np.zeros(ng); ndev_all = np.zeros(ng)
    hours = []
    for p in sorted(glob.glob(os.path.join(out, 'cpt_shards', '*.npz'))):
        z = np.load(p)
        dev, trc, sec = z['t_dev'], z['t_tract'].astype(np.int64), z['t_sec'][:, q].astype(np.float64)
        m = sec > 0
        dev, trc, sec = dev[m], trc[m], sec[m]
        ud, inv = np.unique(dev, return_inverse=True)
        tot = np.bincount(inv, weights=sec)
        h = home.reindex(ud).values.astype(np.int64)
        hours.append(pd.DataFrame({'dev': ud, 'home': h, 'hours': tot / 3600}))
        np.add.at(pooled, (h[inv], trc), sec)
        np.add.at(ndev_all, h, 1)
        ok = (tot / 3600) >= min_hours
        mu = sec / tot[inv]
        sel = ok[inv]
        np.add.at(theta_sum, (h[inv][sel], trc[sel]), mu[sel])
        np.add.at(ndev, h[ok], 1)
    theta = theta_sum / np.maximum(ndev, 1)[:, None]
    pooled = pooled / np.maximum(pooled.sum(1), 1)[:, None]
    H = pd.concat(hours)
    tag = 'cpt%d' % tau
    np.savez(os.path.join(out, 'theta_%s.npz' % tag), geoids=np.array(geo), theta=theta, devices=ndev.astype(int),
             theta_pooled=pooled, devices_any=ndev_all.astype(int), tau=tau, min_hours=min_hours)
    H.to_csv(os.path.join(out, 'device_hours_%s.csv' % tag), index=False)
    print('tau %d min: %d devices with gap-free time, %d with at least %.1f hours (median %.2f hours); '
          'home tracts with devices: %d' % (tau, len(H), int(ndev.sum()), min_hours, H.hours.median(), int((ndev > 0).sum())))


if __name__ == '__main__':
    step = sys.argv[1]
    if step == 'shards':
        run(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 4)
    elif step == 'combine':
        combine(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]) if len(sys.argv) > 4 else 1.0)
    else:
        raise SystemExit(__doc__)
