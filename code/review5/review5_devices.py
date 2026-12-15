"""review5_devices.py - device-level checks for review 5, from the shards of the time estimator (CPT seconds by device,
tract, and period of the day). Only tract-level aggregates are written.

  python3 review5_devices.py PINGS_DIR PROJECT_DIR PRIVATE_OUT [PART]      PART: homes, tableG, or all (default)

PINGS_DIR    folder with kc_devices.csv, kc_tract_raster.json, pn_shards/ and cpt_shards/ (outside Dropbox)
PROJECT_DIR  the project folder (Analysis/ame/inputs/nodal_covariates.csv, Analysis/exposure/tract_exposure_measures.csv)
PRIVATE_OUT  folder for the tract-by-tract matrices (outside Dropbox)

1. Estimated homes against night-time pings. For every device used in the main estimates (estimated home in a King County
   tract, at least one hour of assigned time), the night tract is the tract with the most assigned time from 10 p.m. to
   9 a.m. Agreement with the estimated home is tabulated by type of tract. Relational strengths are recomputed for the
   devices whose night tract agrees with their estimated home (corroborated homes), and with every device with at least
   one hour at night assigned to its night tract (night homes). Out-degrees by home tract are computed over all hours and
   over daytime hours (9 a.m. to 10 p.m.), so that selecting devices by their night-time presence does not drive them.
2. Periods of the day and week on a common set of devices: relational strengths for each period over the devices with at
   least one hour of assigned time in every period.
3. A bound on segregation away from home for people: within each tract, devices are ranked by the foreign-born share of
   the places where they spend time away from home, and the most exposed share pi_j of them is treated as foreign-born.
   Exposures are shrunk toward the tract mean according to each device's hours away from home before ranking.
4. Relational strengths for the estimation choices of S2 Table G that have no saved matrix: a gap threshold of 30 minutes,
   and at least 5, 10, or 25 hours of assigned time.
"""
import sys, os, glob, json
import numpy as np
import pandas as pd

PINGS, PROJ, PRIV = sys.argv[1], sys.argv[2], sys.argv[3]
PART = sys.argv[4] if len(sys.argv) > 4 else 'all'
os.makedirs(PRIV, exist_ok=True)
OUTP = os.path.join(PROJ, 'Analysis', 'sensitivity', 'review5')
os.makedirs(OUTP, exist_ok=True)
TAU_TRACT = [5, 10, 15, 20, 30, 45, 60, 90, 120, 180, 240, 360, 0]

meta = json.load(open(os.path.join(PINGS, 'kc_tract_raster.json')))
geo = meta['geoids']
ng = len(geo)
dv = pd.read_csv(os.path.join(PINGS, 'kc_devices.csv'), dtype={'home_tract': str})
dv = dv[dv.home_tract.isin(set(geo))]
home = pd.Series(pd.Categorical(dv.home_tract, categories=geo).codes, index=dv.UniqueIDs.astype(np.int64).values)
nod = pd.read_csv(os.path.join(PROJ, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'), dtype={'tract10': str})
ex = pd.read_csv(os.path.join(PROJ, 'Analysis', 'exposure', 'tract_exposure_measures.csv'), dtype={'tract10': str})
gpos = {g: i for i, g in enumerate(geo)}
typ = np.array(['?'] * ng, dtype=object)
for g, t in zip(nod.tract10, nod.group):
    typ[gpos[g]] = {'enclave': 'E', 'mixed': 'M', 'native': 'N'}[t]
pi = np.full(ng, np.nan)
for g, v in zip(ex.tract10, ex.pi):
    pi[gpos[g]] = v
popd = ~np.isnan(pi)                                         # the 397 populated tracts

res = {}
if PART in ('all', 'homes'):
    # ---- 1-3: shards of CPT seconds by period ------------------------------------------------------------------------------
    TH = {k: np.zeros((ng, ng)) for k in ('all', 'corr', 'night')}
    NDEV = {k: np.zeros(ng) for k in TH}
    PER = {q: np.zeros((ng, ng)) for q in range(4)}
    NPER = np.zeros(ng)
    OD = {k: [np.zeros(ng), np.zeros(ng)] for k in ('all', 'all_day', 'corr', 'corr_day', 'night', 'night_day')}
    cnt = {k: np.zeros(ng) for k in ('devices', 'night_devices', 'agree', 'night_home_share')}
    DEV = []                                                     # per device: home, hours, away share, away exposure
    for p in sorted(glob.glob(os.path.join(PINGS, 'pn_shards', '*.npz')), key=lambda s: int(os.path.basename(s)[:-4])):
        z = np.load(p)
        dev, trc = z['dev'], z['tract'].astype(np.int64)
        sp = z['same_p'].astype(np.float64)
        kc = trc < ng
        dev, trc, sp = dev[kc], trc[kc], sp[kc]
        ud, inv = np.unique(dev, return_inverse=True)
        sec = sp.sum(1)
        tot = np.bincount(inv, weights=sec, minlength=ud.size)
        h = home.reindex(ud).values
        known = ~np.isnan(h)
        h = np.where(known, h, -1).astype(np.int64)
        okd = known & (tot / 3600 >= 1)
        # night tract: the tract with the most assigned time from 10 p.m. to 9 a.m.
        night = sp[:, 3]
        ntot = np.bincount(inv, weights=night, minlength=ud.size)
        o2 = np.lexsort((night, inv))
        si = inv[o2]
        last = np.r_[si[1:] != si[:-1], True]
        modal = np.full(ud.size, -1, np.int64)
        modal[si[last]] = trc[o2][last]
        nok = okd & (ntot / 3600 >= 1) & (modal >= 0)
        agree = nok & (modal == h)
        share = sec / tot[inv]
        day = sp[:, :3].sum(1)
        dtot = np.bincount(inv, weights=day, minlength=ud.size)
        athome = (trc == h[inv])
        home_sec = np.bincount(inv, weights=sec * athome, minlength=ud.size)
        home_day = np.bincount(inv, weights=day * athome, minlength=ud.size)
        home_night = np.bincount(inv, weights=night * athome, minlength=ud.size)
        for key, sel_dev, hh in (('all', okd, h), ('corr', agree, h), ('night', nok, modal)):
            r = sel_dev[inv]
            np.add.at(TH[key], (hh[inv][r], trc[r]), share[r])
            np.add.at(NDEV[key], hh[sel_dev], 1)
            # out-degree over all hours and over daytime hours (home tract of the variant)
            at_h = (trc == hh[inv])
            hs = np.bincount(inv, weights=sec * at_h, minlength=ud.size)
            hd = np.bincount(inv, weights=day * at_h, minlength=ud.size)
            np.add.at(OD[key][0], hh[sel_dev], (1 - hs / tot)[sel_dev])
            np.add.at(OD[key][1], hh[sel_dev], np.ones(sel_dev.sum()))
            dsel = sel_dev & (dtot / 3600 >= 1)
            np.add.at(OD[key + '_day'][0], hh[dsel], (1 - hd / np.maximum(dtot, 1))[dsel])
            np.add.at(OD[key + '_day'][1], hh[dsel], np.ones(dsel.sum()))
        np.add.at(cnt['devices'], h[okd], 1)
        np.add.at(cnt['night_devices'], h[nok], 1)
        np.add.at(cnt['agree'], h[agree], 1)
        nsh = okd & (ntot / 3600 >= 1)
        np.add.at(cnt['night_home_share'], h[nsh], (home_night / np.maximum(ntot, 1))[nsh])
        # periods on a common set of devices
        tq = np.column_stack([np.bincount(inv, weights=sp[:, q], minlength=ud.size) for q in range(4)])
        com = okd & (tq / 3600 >= 1).all(1)
        r = com[inv]
        for q in range(4):
            np.add.at(PER[q], (h[inv][r], trc[r]), sp[r, q] / tq[inv[r], q])
        np.add.at(NPER, h[com], 1)
        # device exposure away from home over the populated tracts
        awayk = (~athome) & popd[trc]
        aw = np.bincount(inv, weights=share * awayk, minlength=ud.size)
        ae = np.bincount(inv, weights=share * awayk * np.nan_to_num(pi[trc]), minlength=ud.size)
        ok = okd & (aw > 0) & popd[np.maximum(h, 0)]
        DEV.append(pd.DataFrame({'home': h[ok], 'hours': tot[ok] / 3600, 'w': aw[ok], 'e': ae[ok] / aw[ok]}))

    for k in TH:
        TH[k] = TH[k] / np.maximum(NDEV[k], 1)[:, None]
    for q in range(4):
        PER[q] = PER[q] / np.maximum(NPER, 1)[:, None]
    odv = {k: v[0] / np.maximum(v[1], 1) for k, v in OD.items()}
    np.savez(os.path.join(PRIV, 'homes.npz'), geoids=np.array(geo), theta_all=TH['all'], theta_corr=TH['corr'],
             theta_night=TH['night'], devices_all=NDEV['all'], devices_corr=NDEV['corr'], devices_night=NDEV['night'],
             **{'outdeg_' + k: v for k, v in odv.items()})
    np.savez(os.path.join(PRIV, 'periods_common.npz'), geoids=np.array(geo), devices=NPER,
             **{'theta_p%d' % q: PER[q] for q in range(4)})

    # agreement by type of home tract (devices and tract means)
    T = pd.DataFrame({'tract10': geo, 'type': typ, 'devices': cnt['devices'], 'night_devices': cnt['night_devices'],
                      'agree': cnt['agree'], 'night_home_share': cnt['night_home_share'] / np.maximum(cnt['night_devices'], 1),
                      'outdeg_all': odv['all'], 'outdeg_all_day': odv['all_day'], 'outdeg_corr': odv['corr'],
                      'outdeg_corr_day': odv['corr_day'], 'outdeg_night': odv['night'], 'outdeg_night_day': odv['night_day'],
                      'devices_corr': NDEV['corr'], 'devices_night': NDEV['night']})
    T = T[popd]
    T['agree_share'] = T.agree / T.night_devices.clip(lower=1)
    T.to_csv(os.path.join(OUTP, 'home_validation_by_tract.csv'), index=False)
    by = {}
    for t in 'EMN':
        m = T.type == t
        by[t] = {'tracts': int(m.sum()), 'devices': int(T.devices[m].sum()), 'night_devices': int(T.night_devices[m].sum()),
                 'agree_devices': int(T.agree[m].sum()),
                 'agree_share_of_night_devices': float(T.agree[m].sum() / T.night_devices[m].sum()),
                 'agree_share_of_all_devices': float(T.agree[m].sum() / T.devices[m].sum()),
                 'mean_tract_agree_share': float(T.agree_share[m].mean()),
                 'mean_tract_night_home_share': float(T.night_home_share[m].mean())}
    res['homes_by_type'] = by
    res['homes_all'] = {'devices': int(T.devices.sum()), 'night_devices': int(T.night_devices.sum()),
                        'agree_devices': int(T.agree.sum()), 'mean_tract_night_home_share': float(T.night_home_share.mean())}
    res['periods_common_devices'] = int(NPER[popd].sum())

    # ---- 3: bound for people ---------------------------------------------------------------------------------------------------
    Dv = pd.concat(DEV, ignore_index=True)
    Dv['hours_away'] = Dv.hours * Dv.w
    tm = Dv.groupby('home').apply(lambda g: np.average(g.e, weights=g.w))
    Dv['ebar'] = Dv.home.map(tm)
    dev2 = (Dv.e - Dv.ebar) ** 2
    X = np.column_stack([np.ones(len(Dv)), 1 / Dv.hours_away.clip(lower=0.25)])
    cf = np.linalg.lstsq(X, dev2.values, rcond=None)[0]
    tau2, sig2 = max(cf[0], 0.0), max(cf[1], 0.0)
    lam = tau2 / (tau2 + sig2 / Dv.hours_away.clip(lower=0.25))
    Dv['e_shrunk'] = Dv.ebar + lam * (Dv.e - Dv.ebar)
    fb = np.zeros(ng); pop = np.zeros(ng)
    for g, f, pp in zip(ex.tract10, ex.fb, ex['pop']):
        fb[gpos[g]] = f; pop[gpos[g]] = pp
    nb = pop - fb


    def bound(col):
        Ef = np.full(ng, np.nan); En = np.full(ng, np.nan); Em = np.full(ng, np.nan)
        for j, g in Dv.groupby('home'):
            g = g.sort_values(col, ascending=False)
            m = int(round(pi[j] * len(g)))
            m = min(max(m, 1), len(g) - 1) if len(g) > 1 else 0
            top, bot = g.iloc[:m], g.iloc[m:]
            Em[j] = np.average(g.e, weights=g.w)
            Ef[j] = np.average(top.e, weights=top.w) if m > 0 else Em[j]
            En[j] = np.average(bot.e, weights=bot.w) if len(bot) else Em[j]
        ok = popd & ~np.isnan(Em)
        gap_random = 100 * ((fb * Em)[ok].sum() / fb[ok].sum() - (nb * Em)[ok].sum() / nb[ok].sum())
        gap_sorted = 100 * ((fb * Ef)[ok].sum() / fb[ok].sum() - (nb * En)[ok].sum() / nb[ok].sum())
        delta = 100 * np.nanmean((Ef - En)[ok])
        return {'gap_random': gap_random, 'gap_sorted': gap_sorted, 'mean_within_tract_difference': delta}


    res['bound'] = {'devices': int(len(Dv)), 'tau2': tau2, 'sigma2_per_hour': sig2,
                    'median_shrinkage_weight': float(lam.median()),
                    'raw': bound('e'), 'shrunk': bound('e_shrunk')}

if PART in ('all', 'tableG'):
    # ---- 4: estimation choices without a saved matrix ---------------------------------------------------------------------------
    def theta_cpt(tau, min_hours):
        q = TAU_TRACT.index(tau)
        th = np.zeros((ng, ng)); nd = np.zeros(ng)
        for p in sorted(glob.glob(os.path.join(PINGS, 'cpt_shards', '*.npz'))):
            z = np.load(p)
            dev, trc, sec = z['t_dev'], z['t_tract'].astype(np.int64), z['t_sec'][:, q].astype(np.float64)
            m = sec > 0
            dev, trc, sec = dev[m], trc[m], sec[m]
            ud, inv = np.unique(dev, return_inverse=True)
            tot = np.bincount(inv, weights=sec)
            hh = home.reindex(ud).values
            kn = ~np.isnan(hh)
            hh = np.where(kn, hh, 0).astype(np.int64)
            ok = kn & (tot / 3600 >= min_hours)
            sel = ok[inv]
            np.add.at(th, (hh[inv][sel], trc[sel]), (sec / tot[inv])[sel])
            np.add.at(nd, hh[ok], 1)
        return th / np.maximum(nd, 1)[:, None], nd


    G = {}
    for lab, tau, mh in (('cpt30', 30, 1.0), ('cpt60_min5', 60, 5.0), ('cpt60_min10', 60, 10.0), ('cpt60_min25', 60, 25.0),
                         ('cpt60_check', 60, 1.0)):
        th, nd = theta_cpt(tau, mh)
        G['theta_' + lab] = th
        G['devices_' + lab] = nd
        res.setdefault('tableG_devices', {})[lab] = int(nd[popd].sum())
    np.savez(os.path.join(PRIV, 'tableG.npz'), geoids=np.array(geo), **G)
    if os.path.exists(os.path.join(PRIV, 'homes.npz')):
        H0 = np.load(os.path.join(PRIV, 'homes.npz'))
        res['check_theta_all_vs_cpt60'] = float(np.abs(H0['theta_all'] - G['theta_cpt60_check'])[np.ix_(popd, popd)].max())
tag = '' if PART == 'all' else '_' + PART
json.dump(res, open(os.path.join(OUTP, 'device_checks%s.json' % tag), 'w'), indent=1, default=float)
json.dump(res, open(os.path.join(PRIV, 'device_checks%s.json' % tag), 'w'), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
