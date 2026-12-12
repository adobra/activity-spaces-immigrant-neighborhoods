"""theta_from_pings.py

Rebuilds the manuscript's tract-to-tract activity-space matrix (theta) from the SafeGraph pings.

  * Home tract: the device's home block group in SafeGraph's home-location files (2010 geography).
    Devices whose home locations disagree, or whose code is malformed, are dropped.
  * Pings are kept if they fall in a King County 2010 tract (TIGER 2019 boundaries), found with a
    0.0005-degree raster of the tracts (about 55 m by 38 m; each cell takes the tract under its centre).
  * Time in a tract, as in the manuscript: a device's pings are put in time order and consecutive pings in
    the same tract form a run; the run's time is the gap between its first and last ping (a run with one
    ping gets no time). mu[i,k] = device i's time in tract k / its total time.
  * theta[j,k] = mean of mu[i,k] over devices whose home is in tract j.

Steps (each run separately; partial results are kept, so a step can be re-run after an interruption):
  python3 theta_from_pings.py devices OUTDIR HOME_LOCATIONS_DIR SAFEGRAPH_UNIQUE_IDS_CSV
  python3 theta_from_pings.py raster  OUTDIR TIGER_ZIP
  python3 theta_from_pings.py shards  OUTDIR PING_DIR DEVICES_CSV N   (processes the next N ping files)
  python3 theta_from_pings.py combine OUTDIR DEVICES_CSV
DEVICES_CSV (OUTDIR/kc_devices.csv, written by the devices step) has UniqueIDs, GroupIDs and home_tract.
"""
import sys, os, glob, time, json
import numpy as np
import pandas as pd

RES = 0.0005


def read_tracts(zpath):
    """TIGER/Line tract shapefile read straight from its zip: attribute records and polygon edges."""
    import zipfile, struct
    z = zipfile.ZipFile(zpath)
    nm = {n.rsplit('.', 1)[-1].lower(): n for n in z.namelist()}
    dbf = z.read(nm['dbf']); shp = z.read(nm['shp'])
    nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12])
    fields = []; off = 32
    while dbf[off] != 0x0D:
        d = dbf[off:off + 32]; fields.append((d[:11].split(b'\0')[0].decode(), d[16])); off += 32
    recs = []
    for i in range(nrec):
        r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]; p = 1; rec = {}
        for name, ln in fields:
            rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
        recs.append(rec)
    polys = []; off = 100
    while off < len(shp):
        _, clen = struct.unpack('>ii', shp[off:off + 8]); c = shp[off + 8: off + 8 + clen * 2]; off += 8 + clen * 2
        if struct.unpack('<i', c[:4])[0] == 0:
            polys.append(None); continue
        box = struct.unpack('<4d', c[4:36]); npart, npt = struct.unpack('<ii', c[36:44])
        parts = list(struct.unpack('<%di' % npart, c[44:44 + 4 * npart])) + [npt]
        pts = np.frombuffer(c[44 + 4 * npart: 44 + 4 * npart + 16 * npt], dtype='<f8').reshape(-1, 2)
        polys.append((box, np.vstack([np.hstack([pts[a:b - 1], pts[a + 1:b]]) for a, b in zip(parts[:-1], parts[1:])])))
    return recs, polys


def build_raster(out, tiger_zip):
    """Scan-line fill of every King County tract onto the raster (cell centres, even-odd rule)."""
    recs, polys = read_tracts(tiger_zip)
    kc = [(r['GEOID'], p) for r, p in zip(recs, polys) if r['COUNTYFP'] == '033' and p is not None]
    geoids = [g for g, _ in kc]
    xmin = min(p[0][0] for _, p in kc); ymin = min(p[0][1] for _, p in kc)
    xmax = max(p[0][2] for _, p in kc); ymax = max(p[0][3] for _, p in kc)
    nx, ny = int(np.ceil((xmax - xmin) / RES)), int(np.ceil((ymax - ymin) / RES))
    ras = np.full((ny, nx), -1, dtype=np.int16)
    for t, (g, ((bx0, by0, bx1, by1), E)) in enumerate(kc):
        r0 = max(0, int(np.floor((by0 - ymin) / RES))); r1 = min(ny - 1, int(np.ceil((by1 - ymin) / RES)))
        ys = ymin + (np.arange(r0, r1 + 1) + 0.5) * RES
        x1, y1, x2, y2 = E[:, 0], E[:, 1], E[:, 2], E[:, 3]
        cross = (y1[None, :] > ys[:, None]) != (y2[None, :] > ys[:, None])
        for ri in range(ys.size):
            e = np.flatnonzero(cross[ri])
            if e.size < 2:
                continue
            y = ys[ri]
            xs = np.sort(x1[e] + (y - y1[e]) * (x2[e] - x1[e]) / (y2[e] - y1[e]))
            for a, b in zip(xs[0::2], xs[1::2]):
                c0 = max(0, int(np.ceil((a - xmin) / RES - 0.5))); c1 = min(nx - 1, int(np.floor((b - xmin) / RES - 0.5)))
                if c1 >= c0:
                    seg = ras[r0 + ri, c0:c1 + 1]
                    seg[seg < 0] = t
    np.save(os.path.join(out, 'kc_tract_raster.npy'), ras)
    json.dump({'xmin': xmin, 'ymin': ymin, 'res': RES, 'geoids': geoids}, open(os.path.join(out, 'kc_tract_raster.json'), 'w'))
    print('raster %d x %d, cells inside a tract: %d, tracts: %d' % (ny, nx, int((ras >= 0).sum()), len(geoids)))


def find_devices(out, home_dir, ids_csv):
    """Devices with a King County home block group in SafeGraph's home-location files, linked to the ping IDs."""
    import multiprocessing as mp
    files = sorted(glob.glob(os.path.join(home_dir, 'part-*.csv')))
    with mp.Pool(4) as pool:
        h = pd.concat(pool.map(_homes, files))
    g = h.groupby('sgid').cbg.nunique()
    conflict = set(g[g > 1].index)
    h = h[~h.sgid.isin(conflict)].drop_duplicates('sgid')
    u = pd.read_csv(ids_csv, dtype={'SafegraphIDs': str})
    m = u.merge(h, left_on='SafegraphIDs', right_on='sgid')
    m = m[m.cbg.str.fullmatch(r'53033\d{7}') & m.UniqueIDs.notna()].copy()
    m['UniqueIDs'] = m.UniqueIDs.astype(np.int64)
    m['home_tract'] = m.cbg.str[:11]
    m[['UniqueIDs', 'GroupIDs', 'SampleSize', 'cbg', 'home_tract']].to_csv(os.path.join(out, 'kc_devices.csv'), index=False)
    print('King County-home devices in the home files: %d (dropped %d with conflicting homes); with WA pings: %d; home tracts: %d'
          % (len(h), len(conflict), len(m), m.home_tract.nunique()))


def _homes(p):   # only lines that can hold a King County block group are parsed
    rows = []
    with open(p, encoding='utf-8', errors='replace') as f:
        header = f.readline().rstrip('\n').split(',')
        ci, si = header.index('census_block_group'), header.index('safegraph_id')
        for line in f:
            if ',53033' in line:
                parts = line.rstrip('\n').split(',')
                if len(parts) == len(header) and parts[ci].startswith('53033'):
                    rows.append((parts[ci], parts[si]))
    return pd.DataFrame(rows, columns=['cbg', 'sgid'])


def process_shard(path, out, keep, meta, ras):
    """One ping file -> per (device, tract): seconds and number of pings, for King County-home devices."""
    t0 = time.time(); ids, ts, tr = [], [], []; n_all = 0
    for ch in pd.read_csv(path, usecols=['UniqueIDs', 'latitude', 'longitude', 'utc_timestamp'], chunksize=4_000_000,
                          dtype={'UniqueIDs': np.int64, 'latitude': np.float64, 'longitude': np.float64, 'utc_timestamp': np.int64}):
        n_all += len(ch)
        u = ch.UniqueIDs.values
        m = (u < keep.size) & keep[np.minimum(u, keep.size - 1)]
        if not m.any():
            continue
        lat, lon = ch.latitude.values[m], ch.longitude.values[m]
        c = np.floor((lon - meta['xmin']) / RES).astype(np.int64); r = np.floor((lat - meta['ymin']) / RES).astype(np.int64)
        ok = (c >= 0) & (c < ras.shape[1]) & (r >= 0) & (r < ras.shape[0])
        t = np.full(lat.size, -1, np.int16); t[ok] = ras[r[ok], c[ok]]
        k = t >= 0
        ids.append(u[m][k]); ts.append(ch.utc_timestamp.values[m][k]); tr.append(t[k])
    if ids:
        ids, ts, tr = np.concatenate(ids), np.concatenate(ts), np.concatenate(tr)
    else:
        ids, ts, tr = (np.zeros(0, np.int64),) * 2 + (np.zeros(0, np.int16),)
    o = np.lexsort((ts, ids)); ids, ts, tr = ids[o], ts[o], tr[o]
    if ids.size:
        new = np.ones(ids.size, bool); new[1:] = (ids[1:] != ids[:-1]) | (tr[1:] != tr[:-1])
        start = np.flatnonzero(new); end = np.r_[start[1:], ids.size] - 1
        dur = (ts[end] - ts[start]).astype(np.int64)
        key = ids[start] * 1000 + tr[start]
        uk, inv = np.unique(key, return_inverse=True)
        sec = np.bincount(inv, weights=dur); runs = np.bincount(inv)
        pk = np.unique(ids * 1000 + tr, return_counts=True)[1]          # pings per (device, tract), same key order
    else:
        uk = np.zeros(0, np.int64); sec = runs = pk = np.zeros(0)
    name = os.path.basename(path).split('.')[0]
    np.savez(os.path.join(out, 'shards', name + '.npz'), dev=uk // 1000, tract=(uk % 1000).astype(np.int16),
             sec=sec, pings=pk, runs=runs, n_all=n_all, n_kc=ids.size, tmin=ts.min() if ts.size else 0, tmax=ts.max() if ts.size else 0)
    return '%s: %d pings read, %d King County-home pings in King County tracts, %d device-tract pairs, %.0f s' % (
        name, n_all, ids.size, uk.size, time.time() - t0)


def run_shards(out, ping_dir, devices_csv, n):
    import multiprocessing as mp
    os.makedirs(os.path.join(out, 'shards'), exist_ok=True)
    d = pd.read_csv(devices_csv, dtype={'home_tract': str})
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json')))
    d = d[d.home_tract.isin(set(meta['geoids']))]
    uid = d.UniqueIDs.astype(np.int64).values
    keep = np.zeros(int(uid.max()) + 1, bool); keep[uid] = True
    files = sorted(glob.glob(os.path.join(ping_dir, '[0-9]*.csv.gz')), key=lambda p: int(os.path.basename(p).split('.')[0]))
    todo = [p for p in files if not os.path.exists(os.path.join(out, 'shards', os.path.basename(p).split('.')[0] + '.npz'))][:n]
    ras = np.load(os.path.join(out, 'kc_tract_raster.npy'))
    global _args
    _args = (out, keep, meta, ras)
    with mp.Pool(4) as pool:
        for msg in pool.imap_unordered(_one, todo):
            print(msg, flush=True)
    left = len([p for p in files if not os.path.exists(os.path.join(out, 'shards', os.path.basename(p).split('.')[0] + '.npz'))])
    print('files: %d | still to do: %d' % (len(files), left))


def _one(p):
    return process_shard(p, *_args)


def combine(out, devices_csv):
    meta = json.load(open(os.path.join(out, 'kc_tract_raster.json'))); geoids = meta['geoids']; n = len(geoids)
    parts = [np.load(p) for p in sorted(glob.glob(os.path.join(out, 'shards', '*.npz')))]
    dev = np.concatenate([p['dev'] for p in parts]); tr = np.concatenate([p['tract'] for p in parts])
    sec = np.concatenate([p['sec'] for p in parts]); pings = np.concatenate([p['pings'] for p in parts])
    d = pd.read_csv(devices_csv, dtype={'home_tract': str})
    d['UniqueIDs'] = d.UniqueIDs.astype(np.int64)
    d = d.drop_duplicates('UniqueIDs').set_index('UniqueIDs')
    pos = {g: i for i, g in enumerate(geoids)}
    home = d.home_tract.map(pos).reindex(dev).values
    df = pd.DataFrame({'dev': dev, 'home': home, 'tract': tr, 'sec': sec, 'pings': pings}).dropna(subset=['home'])
    df['home'] = df.home.astype(int)
    tot = df.groupby('dev').sec.transform('sum')
    stats = {'devices_with_kc_pings': int(df.dev.nunique()), 'kc_pings': int(df.pings.sum()),
             'devices_with_time': int(df[tot > 0].dev.nunique()), 'files': len(parts),
             'tmin': int(min(p['tmin'] for p in parts if p['n_kc'] > 0)), 'tmax': int(max(p['tmax'] for p in parts))}
    df = df[tot > 0].copy(); df['mu'] = df.sec / tot[tot > 0]
    ndev = df.groupby('home').dev.nunique().reindex(range(n), fill_value=0).values
    theta = np.zeros((n, n)); np.add.at(theta, (df.home.values, df.tract.values), df.mu.values)
    with np.errstate(invalid='ignore', divide='ignore'):
        theta = theta / ndev[:, None]
    # also the total time in hours (not normalised by device), for weighting checks
    hours = np.zeros((n, n)); np.add.at(hours, (df.home.values, df.tract.values), df.sec.values / 3600)
    np.savez(os.path.join(out, 'theta_kc_tract2010.npz'), theta=theta, hours=hours, devices=ndev, geoids=np.array(geoids))
    long = pd.DataFrame({'home_tract10': np.repeat(geoids, n), 'visited_tract10': np.tile(geoids, n),
                         'theta': theta.ravel(), 'hours': hours.ravel()})
    long = long[long.hours > 0]
    long.to_csv(os.path.join(out, 'theta_kc_tract2010_long.csv'), index=False)
    pd.DataFrame({'tract10': geoids, 'devices': ndev}).to_csv(os.path.join(out, 'devices_by_home_tract.csv'), index=False)
    stats['home_tracts_with_devices'] = int((ndev > 0).sum())
    json.dump(stats, open(os.path.join(out, 'theta_stats.json'), 'w'), indent=1)
    print(json.dumps(stats, indent=1))


if __name__ == '__main__':
    cmd, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    if cmd == 'devices':
        find_devices(out, sys.argv[3], sys.argv[4])
    elif cmd == 'raster':
        build_raster(out, sys.argv[3])
    elif cmd == 'shards':
        run_shards(out, sys.argv[3], sys.argv[4], int(sys.argv[5]))
    elif cmd == 'combine':
        combine(out, sys.argv[3])
