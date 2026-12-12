"""ping_times.py - pings by local time of day, for Fig 1.

Counts the same pings as theta_from_pings.py (devices with a home in King County, pings inside King County tracts)
by local date and 10-minute interval of the local day.

  python3 ping_times.py shards  OUTDIR PING_DIR N [WORKERS]   processes the next N ping files (resumable)
  python3 ping_times.py combine OUTDIR                        writes OUTDIR/pings_by_local_time.csv
OUTDIR is the output folder of theta_from_pings.py (it reads kc_devices.csv and the tract raster from it).
Local time is Pacific time: UTC-7 before 2018-11-04 09:00 UTC, when daylight saving time ended, and UTC-8 after.
"""
import sys, os, glob, time, json
import numpy as np
import pandas as pd

RES = 0.0005
DST_END = 1541322000                    # 2018-11-04 09:00:00 UTC (02:00 PDT became 01:00 PST)
DAY0 = '2018-10-31'                     # first local date (the data start at 2018-11-01 00:00 UTC = Oct 31 17:00 PDT)
NDAYS, BIN = 92, 600                    # local dates covered; 10-minute intervals
EPOCH0 = int(pd.Timestamp(DAY0).value // 10**9)


def local_index(ts):
    """UTC seconds -> (local day index from DAY0, 10-minute interval of the local day)."""
    ls = ts - np.where(ts < DST_END, 7 * 3600, 8 * 3600) - EPOCH0
    return ls // 86400, (ls % 86400) // BIN


def process(path, out, keep, meta, ras):
    t0 = time.time()
    cnt = np.zeros(NDAYS * 144, np.int64)
    for ch in pd.read_csv(path, usecols=['UniqueIDs', 'latitude', 'longitude', 'utc_timestamp'], chunksize=4_000_000,
                          dtype={'UniqueIDs': np.int64, 'latitude': np.float64, 'longitude': np.float64,
                                 'utc_timestamp': np.int64}):
        u = ch.UniqueIDs.values
        m = (u < keep.size) & keep[np.minimum(u, keep.size - 1)]
        if not m.any():
            continue
        lat, lon = ch.latitude.values[m], ch.longitude.values[m]
        c = np.floor((lon - meta['xmin']) / RES).astype(np.int64); r = np.floor((lat - meta['ymin']) / RES).astype(np.int64)
        ok = (c >= 0) & (c < ras.shape[1]) & (r >= 0) & (r < ras.shape[0])
        t = np.full(lat.size, -1, np.int16); t[ok] = ras[r[ok], c[ok]]
        k = t >= 0
        d, b = local_index(ch.utc_timestamp.values[m][k])
        g = (d >= 0) & (d < NDAYS)
        cnt += np.bincount(d[g] * 144 + b[g], minlength=NDAYS * 144)
    name = os.path.basename(path).split('.')[0]
    np.save(os.path.join(out, 'time_shards', name + '.npy'), cnt)
    return '%s: %d pings counted, %.0f s' % (name, cnt.sum(), time.time() - t0)


def _one(p):
    return process(p, *_args)


def run(out, ping_dir, n, workers=4):
    import multiprocessing as mp
    os.makedirs(os.path.join(out, 'time_shards'), exist_ok=True)
    d = pd.read_csv(os.path.join(out, 'kc_devices.csv'), dtype={'home_tract': str})
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
    d = d[d.home_tract.isin(set(meta['geoids']))]
    uid = d.UniqueIDs.astype(np.int64).values
    keep = np.zeros(int(uid.max()) + 1, bool); keep[uid] = True
    files = sorted(glob.glob(os.path.join(ping_dir, '[0-9]*.csv.gz')), key=lambda p: int(os.path.basename(p).split('.')[0]))
    done = lambda p: os.path.exists(os.path.join(out, 'time_shards', os.path.basename(p).split('.')[0] + '.npy'))
    todo = [p for p in files if not done(p)][:n]
    ras = np.load(os.path.join(out, 'kc_tract_raster.npy'))
    global _args
    _args = (out, keep, meta, ras)
    with mp.Pool(workers) as pool:
        for msg in pool.imap_unordered(_one, todo):
            print(msg, flush=True)
    print('files: %d | still to do: %d' % (len(files), len([p for p in files if not done(p)])), flush=True)


def combine(out):
    parts = sorted(glob.glob(os.path.join(out, 'time_shards', '*.npy')))
    cnt = sum(np.load(p) for p in parts).reshape(NDAYS, 144)
    dates = pd.date_range(DAY0, periods=NDAYS, freq='D')
    rows = pd.DataFrame({'local_date': np.repeat(dates.strftime('%Y-%m-%d'), 144),
                         'weekday': np.repeat(dates.day_name(), 144),
                         'interval_start': np.tile(['%02d:%02d' % divmod(10 * i, 60) for i in range(144)], NDAYS),
                         'pings': cnt.ravel()})
    rows.to_csv(os.path.join(out, 'pings_by_local_time.csv'), index=False)
    print('%d files, %d pings, written to %s' % (len(parts), cnt.sum(), os.path.join(out, 'pings_by_local_time.csv')))


if __name__ == '__main__':
    step = sys.argv[1]
    if step == 'shards':
        run(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 4)
    elif step == 'combine':
        combine(sys.argv[2])
    else:
        raise SystemExit(__doc__)
