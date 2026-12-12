"""make_figures_rev11.py - figures and maps for the revised manuscript (PLOS ONE sizes: 7.5 in wide at most).

Run:  python3 make_figures_rev11.py PROJECT_DIR OUT_DIR
  PROJECT_DIR  the project folder (reads Data/tiger, Analysis/exposure, Analysis/ame, Data/Facebook ...)
Also reads Analysis/sensitivity/benchmarks_by_tract.csv and robustness_tract.json (robustness_tract.py) for the
gravity benchmark of the exposure map and of the figure of trips out and visitors in, and benchmarks_by_tract_rev8.csv
(robustness_rev8.py), whose inward benchmark keeps each origin's observed time away from home, when it is present.
  OUT_DIR      where the PDF and PNG files go
Tract outlines: the Census cartographic boundary file (cb_2019_53_tract_500k, trimmed at the shoreline) when it is
in Data (as the unzipped folder or the zip), otherwise the TIGER/Line tracts (which extend over the lakes).
Needs numpy, pandas and matplotlib.
"""
import sys, os, json, zipfile, struct
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm, ListedColormap

PROJ, OUT = sys.argv[1:3]
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plosfig
from matplotlib.patheffects import withStroke

INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
COL = {'enclave': '#257de0', 'mixed': '#f47230', 'native': '#00b894'}
NAME = {'enclave': 'Enclave', 'mixed': 'Mixed', 'native': 'Native'}
BLUES = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']
DIVERGE = ['#0f4a96', '#2370cd', '#6aabf1', '#b6d5f8', '#efefef', '#f6c1bd', '#ef8a84', '#e0484a', '#a8282a']
plosfig.style()
plt.rcParams.update({'axes.titlelocation': 'left'})


def save(fig, name):
    plosfig.finish(fig, OUT, name)


def panel_letter(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=11, fontweight='bold', color=INK, ha='right', va='bottom')


# ---- tract outlines --------------------------------------------------------------------------------------------------
def read_rings(path, keep=lambda rec: rec.get('COUNTYFP') == '033', key='GEOID'):
    if path.endswith('.zip'):
        z = zipfile.ZipFile(path); nm = {n.rsplit('.', 1)[-1].lower(): n for n in z.namelist()}
        dbf = z.read(nm['dbf']); shp = z.read(nm['shp'])
    else:                                    # path without extension: an unzipped shapefile
        dbf = open(path + '.dbf', 'rb').read(); shp = open(path + '.shp', 'rb').read()
    nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12]); flds = []; off = 32
    while dbf[off] != 0x0D:
        d = dbf[off:off + 32]; flds.append((d[:11].split(b'\0')[0].decode(), d[16])); off += 32
    recs = []
    for i in range(nrec):
        r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]; p = 1; rec = {}
        for name, ln in flds:
            rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
        recs.append(rec)
    out = {}; off = 100; i = 0
    while off < len(shp):
        _, clen = struct.unpack('>ii', shp[off:off + 8]); c = shp[off + 8: off + 8 + clen * 2]; off += 8 + clen * 2
        rec = recs[i]; i += 1
        if struct.unpack('<i', c[:4])[0] == 0 or not keep(rec):
            continue
        npart, npt = struct.unpack('<ii', c[36:44])
        parts = list(struct.unpack('<%di' % npart, c[44:44 + 4 * npart])) + [npt]
        pts = np.frombuffer(c[44 + 4 * npart: 44 + 4 * npart + 16 * npt], dtype='<f8').reshape(-1, 2)
        out[rec[key]] = [pts[a:b] for a, b in zip(parts[:-1], parts[1:])]
    return out


CB = [os.path.join(PROJ, 'Data', 'cb_2019_53_tract_500k', 'cb_2019_53_tract_500k'),
      os.path.join(PROJ, 'Data', 'tiger', 'cb_2019_53_tract_500k', 'cb_2019_53_tract_500k'),
      os.path.join(PROJ, 'Data', 'cb_2019_53_tract_500k.zip'), os.path.join(PROJ, 'Data', 'tiger', 'cb_2019_53_tract_500k.zip')]
CB = [c for c in CB if os.path.exists(c if c.endswith('.zip') else c + '.shp')]
SHORELINE = bool(CB)
RINGS = read_rings(CB[0] if CB else os.path.join(PROJ, 'Data', 'tiger', 'tl_2019_53_tract.zip'))
KX = np.cos(np.radians(47.45))


def tract_path(rings):
    verts, codes = [], []
    for r in rings:
        xy = np.column_stack([r[:, 0] * KX, r[:, 1]])
        verts.extend(xy); codes.extend([Path.MOVETO] + [Path.LINETO] * (len(xy) - 2) + [Path.CLOSEPOLY])
    return Path(np.array(verts), codes)


PATHS = {g: tract_path(r) for g, r in RINGS.items()}
WATER_SRC = [os.path.join(PROJ, 'Data', 'tl_2019_53033_areawater', 'tl_2019_53033_areawater'),
             os.path.join(PROJ, 'Data', 'tiger', 'tl_2019_53033_areawater', 'tl_2019_53033_areawater')]
WATER_SRC = [w for w in WATER_SRC if os.path.exists(w + '.shp')]
WATER = []
if WATER_SRC:   # lakes and rivers larger than 5 hectares, drawn over the tracts
    W = read_rings(WATER_SRC[0], keep=lambda rec: float(rec.get('AWATER') or 0) > 5e4, key='HYDROID')
    WATER = [tract_path(r) for r in W.values()]


def draw_map(ax, colors, edge='white', lw=0.15, missing='#f4f4f4'):
    for g, p in PATHS.items():
        ax.add_patch(PathPatch(p, facecolor=colors.get(g, missing), edgecolor=edge, linewidth=lw))
    for p in WATER:
        ax.add_patch(PathPatch(p, facecolor='white', edgecolor='#9a9a9a', linewidth=0.3, zorder=3))
    xs = np.concatenate([np.concatenate(r)[:, 0] for r in RINGS.values()]) * KX
    ys = np.concatenate([np.concatenate(r)[:, 1] for r in RINGS.values()])
    ax.set_xlim(xs.min() - 0.01, xs.max() + 0.01); ax.set_ylim(ys.min() - 0.01, ys.max() + 0.01)
    ax.set_aspect('equal'); ax.set_axis_off()


def zoom_box(ax):   # Seattle and the inner Eastside, where most tracts are
    ax.set_xlim(-122.46 * KX, -121.98 * KX); ax.set_ylim(47.33, 47.78)


PLACES_COUNTY = [('Seattle', -122.33, 47.64), ('Bellevue', -122.17, 47.60), ('Renton', -122.19, 47.48),
                 ('Kent', -122.23, 47.38), ('Federal Way', -122.32, 47.30), ('Vashon', -122.46, 47.42),
                 ('Redmond', -122.10, 47.68), ('North Bend', -121.78, 47.49), ('Enumclaw', -121.99, 47.20)]
PLACES_ZOOM = [('Seattle', -122.335, 47.625), ('West Seattle', -122.39, 47.555), ('Bellevue', -122.17, 47.605),
               ('Kirkland', -122.20, 47.69), ('Redmond', -122.11, 47.67), ('Renton', -122.19, 47.48),
               ('Burien', -122.35, 47.465), ('Kent', -122.22, 47.385)]


def label_places(ax, places, size=8):
    for name, lon, lat in places:
        ax.text(lon * KX, lat, name, ha='center', va='center', fontsize=size, color=INK, zorder=8,
                path_effects=[withStroke(linewidth=2.4, foreground='white')])


def scale_bar(ax, km, xfrac=0.05, yfrac=0.05):
    """A bar of km kilometers in the lower left corner (map x units are degrees of latitude, about 111.2 km)."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    xa, ya = x0 + xfrac * (x1 - x0), y0 + yfrac * (y1 - y0)
    L = km / 111.2
    ax.plot([xa, xa + L], [ya, ya], color=INK, lw=1.6, solid_capstyle='butt', zorder=9)
    ax.text(xa + L / 2, ya + 0.012 * (y1 - y0), '%d km' % km, ha='center', va='bottom', fontsize=8, color=INK, zorder=9,
            path_effects=[withStroke(linewidth=2.4, foreground='white')])


def colorize(values, cmap, norm):
    return {g: cmap(norm(v)) for g, v in values.items() if np.isfinite(v)}


# ---- data ---------------------------------------------------------------------------------------------------------------
t = pd.read_csv(os.path.join(PROJ, 'Analysis', 'exposure', 'tract_exposure_measures.csv'), dtype={'tract10': str}).set_index('tract10')
nod = pd.read_csv(os.path.join(PROJ, 'Analysis', 'ame', 'inputs', 'nodal_covariates.csv'), dtype={'tract10': str}).set_index('tract10')
assert int(t.devices.sum()) == 75314, t.devices.sum()
# gravity benchmark (robustness_tract.py): the foreign-born share of the places residents would go to, and of the home
# tracts of the visitors a tract would receive, if time away from home followed a gravity model of distance,
# population and jobs fitted to the flows without composition
bm = pd.read_csv(os.path.join(PROJ, 'Analysis', 'sensitivity', 'benchmarks_by_tract.csv'), dtype={'tract10': str}).set_index('tract10')
t['grav_out'] = bm.benchmark_calibrated_out.reindex(t.index); t['grav_in'] = bm.benchmark_calibrated_in.reindex(t.index)
# robustness_rev8.py: the inward benchmark keeps each origin's observed time away from home (weights p_k (1 - theta_kk))
b8 = os.path.join(PROJ, 'Analysis', 'sensitivity', 'benchmarks_by_tract_rev8.csv')
if os.path.exists(b8):
    bm8 = pd.read_csv(b8, dtype={'tract10': str}).set_index('tract10')
    t['grav_out'] = bm8.gravity_out.reindex(t.index); t['grav_in'] = bm8.gravity_in.reindex(t.index)
RT = json.load(open(os.path.join(PROJ, 'Analysis', 'sensitivity', 'robustness_tract.json')))
KEY = {'enclave': 'E', 'mixed': 'M', 'native': 'N'}

# ---- Fig: device coverage (main text) and devices against residents (S2 Appendix) ----------------------------------------
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
def plain_log(axis, ticks):
    axis.set_major_locator(FixedLocator(ticks)); axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:,.0f}' if v >= 1 else f'{v:g}'))
rate = 1000 * t.devices / t['pop']
fig = plt.figure(figsize=(6.5, 3.4))
ax2 = fig.add_axes([0.0, 0.16, 0.47, 0.80])
bounds = [0, 20, 25, 30, 35, 45, 1000]
cm = ListedColormap(BLUES[1:])
norm = BoundaryNorm(bounds, cm.N)
draw_map(ax2, colorize(rate.to_dict(), cm, norm))
label_places(ax2, [p for p in PLACES_COUNTY if p[0] in ('Seattle', 'Bellevue', 'Kent', 'Federal Way', 'North Bend', 'Enumclaw')])
scale_bar(ax2, 10, xfrac=0.62, yfrac=0.04)
cax = fig.add_axes([0.07, 0.11, 0.33, 0.028])
cbm = plt.cm.ScalarMappable(norm=norm, cmap=cm)
cb_ = fig.colorbar(cbm, cax=cax, orientation='horizontal', ticks=bounds[:-1], spacing='uniform')
cb_.ax.set_xticklabels(['0', '20', '25', '30', '35', '45+'])
cb_.set_label('Devices per 1,000 residents', color=INK2); cb_.outline.set_visible(False)
panel_letter(ax2, 'A', x=0.04, y=0.97)
ax = fig.add_axes([0.58, 0.16, 0.40, 0.76])
for g in ('enclave', 'mixed', 'native'):
    d = t[t.group == g]
    ax.scatter(100 * d.pi, 1000 * d.devices / d['pop'], s=10, color=COL[g], edgecolor='white', linewidth=0.3,
               label=NAME[g], zorder=3)
x_, y_ = 100 * t.pi, np.log(rate)
bb1, bb0 = np.polyfit(x_, y_, 1)
xx = np.linspace(x_.min(), x_.max(), 50)
ax.plot(xx, np.exp(bb0 + bb1 * xx), color=INK2, lw=1, zorder=2)
ax.set_yscale('log'); plain_log(ax.yaxis, [10, 20, 30, 50, 100, 200, 500])
ax.set_ylim(8, max(600, rate.max() * 1.1))
ax.set_xlabel('Foreign-born share of residents (%)'); ax.set_ylabel('Devices per 1,000 residents (log scale)')
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
rho = pd.Series(rate.values).corr(pd.Series(t.pi.values), method='spearman')
ax.text(0.97, 0.95, 'Rank correlation %.2f' % rho, transform=ax.transAxes, color=INK, va='top', ha='right')
ax.legend(loc='upper left', handletextpad=0.2, borderaxespad=0.2)
panel_letter(ax, 'B', x=-0.16)
save(fig, 'fig_coverage')
by = rate.groupby(t.group).median()
print('coverage: devices per 1,000 residents, median by type: enclave %.1f, mixed %.1f, native %.1f; Spearman with '
      'foreign-born share %.3f; slope of log rate per point %.4f' % (by['enclave'], by['mixed'], by['native'], rho, bb1))
fig = plt.figure(figsize=(3.7, 3.2))
ax = fig.add_axes([0.20, 0.16, 0.76, 0.80])
for g in ('enclave', 'mixed', 'native'):
    d = t[t.group == g]
    ax.scatter(d['pop'], d.devices, s=9, color=COL[g], edgecolor='white', linewidth=0.3, label=NAME[g], zorder=3)
ax.set_xscale('log'); ax.set_yscale('log')
plain_log(ax.xaxis, [1000, 2000, 5000, 10000]); plain_log(ax.yaxis, [30, 100, 300, 1000, 3000])
lx, ly = np.log(t['pop']), np.log(t.devices)
b1, b0 = np.polyfit(lx, ly, 1); r = np.corrcoef(lx, ly)[0, 1]
xx = np.linspace(lx.min(), lx.max(), 50)
ax.plot(np.exp(xx), np.exp(b0 + b1 * xx), color=INK2, lw=1, zorder=2)
ax.set_xlabel('Residents (ACS 2015–2019)'); ax.set_ylabel('Devices with a home in the tract')
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
ax.text(0.03, 0.95, 'r = %.2f (log scales)' % r, transform=ax.transAxes, color=INK, va='top')
ax.legend(loc='lower right', handletextpad=0.2, borderaxespad=0.2)
save(fig, 'figS2_devices_residents')
print('devices vs residents: r(log) = %.3f, slope %.2f; devices per 1,000 residents: median %.1f, IQR %.1f-%.1f'
      % (r, b1, rate.median(), rate.quantile(.25), rate.quantile(.75)))

# ---- Fig: tract types -----------------------------------------------------------------------------------------------------
fig = plt.figure(figsize=(6.5, 4.0))
ax = fig.add_axes([0.0, 0.02, 0.62, 0.86])
draw_map(ax, {g: COL[v] for g, v in t.group.items()})
ax.set_title('A  King County', fontsize=9, fontweight='bold', loc='left', pad=2)
ax.plot([-122.46 * KX, -121.98 * KX, -121.98 * KX, -122.46 * KX, -122.46 * KX], [47.33, 47.33, 47.78, 47.78, 47.33],
        color=INK2, lw=0.8, ls='--')
label_places(ax, [p for p in PLACES_COUNTY if p[0] not in ('Bellevue', 'Renton', 'Redmond')])
scale_bar(ax, 10, xfrac=0.62, yfrac=0.04)
axz = fig.add_axes([0.63, 0.02, 0.37, 0.86])
draw_map(axz, {g: COL[v] for g, v in t.group.items()}, lw=0.25)
zoom_box(axz)
label_places(axz, PLACES_ZOOM)
scale_bar(axz, 5, xfrac=0.06, yfrac=0.03)
axz.set_title('B  Seattle and the inner Eastside', fontsize=9, fontweight='bold', loc='left', pad=2)
handles = [plt.Line2D([], [], marker='s', ls='', markersize=8, color=COL[g],
                      label='%s (%d tracts)' % (NAME[g], (t.group == g).sum())) for g in ('enclave', 'mixed', 'native')]
fig.legend(handles=handles, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.0), handletextpad=0.3,
           columnspacing=1.5)
save(fig, 'fig_map_tract_types')

# ---- Fig: exposure maps -------------------------------------------------------------------------------------------------
fig = plt.figure(figsize=(6.5, 3.9))
w = 0.325
bounds = [0, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.70]
cms = ListedColormap(BLUES)
nrm = BoundaryNorm(bounds, cms.N)
specs = [('res', 'A  Where residents live'), ('away', 'B  Where residents spend time\n    away from home')]
for i, (k, title) in enumerate(specs):
    ax = fig.add_axes([0.005 + i * (w + 0.008), 0.19, w, 0.70])
    draw_map(ax, colorize(t[k].to_dict(), cms, nrm), lw=0.2)
    zoom_box(ax)
    ax.set_title(title, fontsize=8.5, fontweight='bold', loc='left', pad=3)
    if i == 0:
        label_places(ax, [p for p in PLACES_ZOOM if p[0] in ('Seattle', 'Bellevue', 'Redmond', 'Renton', 'Burien', 'Kent')])
        scale_bar(ax, 5, xfrac=0.06, yfrac=0.03)
cax = fig.add_axes([0.06, 0.12, 0.55, 0.03])
cb_ = fig.colorbar(plt.cm.ScalarMappable(norm=nrm, cmap=cms), cax=cax, orientation='horizontal', ticks=bounds,
                   spacing='uniform')
cb_.ax.set_xticklabels(['0%', '10%', '15%', '20%', '25%', '30%', '40%', '70%'])
cb_.set_label('Foreign-born share', color=INK2); cb_.outline.set_visible(False)
dep = 100 * (t.away - t.grav_out)
dbounds = [-10, -6, -4, -2, -0.5, 0.5, 2, 4, 6, 10]
DIV = list(DIVERGE); DIV[4] = '#d4d4d4'      # neutral class in gray, apart from the white lakes
cmd = ListedColormap(DIV)
nd = BoundaryNorm(dbounds, cmd.N)
ax = fig.add_axes([0.005 + 2 * (w + 0.008), 0.19, w, 0.70])
draw_map(ax, colorize(dep.clip(-9.99, 9.99).to_dict(), cmd, nd), lw=0.2)
zoom_box(ax)
ax.set_title('C  Away from home, minus\n    the gravity benchmark', fontsize=8.5, fontweight='bold', loc='left', pad=3)
cax = fig.add_axes([0.685, 0.12, 0.30, 0.03])
cb_ = fig.colorbar(plt.cm.ScalarMappable(norm=nd, cmap=cmd), cax=cax, orientation='horizontal',
                   ticks=[-6, -2, -0.5, 0.5, 2, 6], spacing='uniform')
cb_.ax.set_xticklabels(['−6', '−2', '', '', '+2', '+6'])
cb_.ax.text(0.5, 1.35, '±0.5', transform=cb_.ax.transAxes, ha='center', va='bottom', color=INK2)
cb_.set_label('Percentage points', color=INK2); cb_.outline.set_visible(False)
save(fig, 'fig_map_exposure')
print('departure from the gravity benchmark (pp): enclave %.2f, mixed %.2f, native %.2f; tracts above +2: %d, below -2: %d; min %.2f, max %.2f'
      % tuple([dep[t.group == g].mean() for g in ('enclave', 'mixed', 'native')] + [(dep > 2).sum(), (dep < -2).sum(), dep.min(), dep.max()]))

# ---- Fig: where residents go and who visits ------------------------------------------------------------------------
tt = pd.read_csv(os.path.join(PROJ, 'Analysis', 'exposure', 'table_time_away_by_destination_type.csv'))
rows = [('enclave', 'Enclave'), ('mixed', 'Mixed'), ('native', 'Native')]
fig = plt.figure(figsize=(6.5, 3.6))
ax2 = fig.add_axes([0.14, 0.15, 0.36, 0.66])
y = np.arange(3)[::-1]
for i, (g, lab) in enumerate(rows):
    obs = tt[(tt.measure == 'time_away_from_home') & (tt.origin_type == g)].iloc[0]
    ben = pd.Series({dg: RT['calibrated_time_away_by_type'][KEY[g]][KEY[dg]] for dg, _ in rows})
    for j, (dg, _) in enumerate(rows):
        yy = y[i] + (1 - j) * 0.24
        ax2.plot([100 * ben[dg], 100 * obs[dg]], [yy, yy], color='#c8c8c8', lw=2, zorder=1)
        ax2.plot(100 * ben[dg], yy, 'o', ms=5.5, mfc='white', mec=COL[dg], mew=1.4, zorder=3)
        ax2.plot(100 * obs[dg], yy, 'o', ms=5.5, color=COL[dg], mec='white', mew=0.6, zorder=4)
ax2.set_yticks(y); ax2.set_yticklabels(['Residents of\n%s tracts' % l.lower() for _, l in rows], color=INK)
ax2.set_xlim(5, 60); ax2.set_ylim(-0.6, 2.6)
ax2.set_xlabel('Share of time away from home (%)')
ax2.grid(axis='x', color=GRID, lw=0.6); ax2.set_axisbelow(True)
for sp in ('top', 'right', 'left'):
    ax2.spines[sp].set_visible(False)
ax2.tick_params(axis='y', length=0)
hl = [plt.Line2D([], [], marker='o', ls='', ms=5.5, color=COL[g], label='in %s tracts' % NAME[g].lower()) for g, _ in rows]
hl += [plt.Line2D([], [], marker='o', ls='', ms=5.5, mfc='white', mec=INK2, label='as the gravity benchmark predicts')]
ax2.legend(handles=hl, loc='lower left', ncol=2, bbox_to_anchor=(-0.30, 1.0), columnspacing=0.8,
           handletextpad=0.1)
panel_letter(ax2, 'A', x=-0.30, y=1.17)
ax = fig.add_axes([0.62, 0.15, 0.36, 0.66])
dx = 100 * (t.comp_out - t.grav_out); dyv = 100 * (t.comp_in - t.grav_in)
lim = 11
ax.axhline(0, color=AXIS, lw=0.8, zorder=1); ax.axvline(0, color=AXIS, lw=0.8, zorder=1)
for g in ('enclave', 'mixed', 'native'):
    m = t.group == g
    ax.scatter(dx[m], dyv[m], s=9, color=COL[g], edgecolor='white', linewidth=0.3, label=NAME[g], zorder=3)
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xticks([-10, -5, 0, 5, 10]); ax.set_yticks([-10, -5, 0, 5, 10])
ax.set_xlabel('Trips out: tracts residents visit\n(percentage points above the benchmark)')
ax.set_ylabel('Visitors in: their home tracts\n(percentage points above the benchmark)')
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
ax.legend(loc='upper left', handletextpad=0.2)
ax.text(lim - 0.4, -lim + 0.6, 'r = %.2f' % np.corrcoef(dx, dyv)[0, 1], ha='right', color=INK)
panel_letter(ax, 'B', x=-0.25, y=1.17)
save(fig, 'fig_trips_and_visitors')
print('departures: corr(trips out, visitors in) = %.3f' % np.corrcoef(dx, dyv)[0, 1])

# ---- Fig: agreement with Neighborhood Patterns -----------------------------------------------------------------------
fig = plt.figure(figsize=(4.6, 4.1))
ax = fig.add_axes([0.17, 0.15, 0.78, 0.80])
for g in ('enclave', 'mixed', 'native'):
    d = t[t.group == g]
    ax.scatter(100 * d.away, 100 * d.np_away, s=11, color=COL[g], edgecolor='white', linewidth=0.3, label=NAME[g], zorder=3)
lo, hi = 12, 38
ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.9, ls='--', zorder=2)
ax.text(36.5, 37.5, 'equal', color=INK2, ha='right', va='top')
ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect('equal')
ax.set_xlabel('SafeGraph: foreign-born share of the places\nwhere residents spend time away from home (%)')
ax.set_ylabel('Neighborhood Patterns Plus: foreign-born share of\nthe places where residents stop away from home (%)')
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
ax.text(0.03, 0.96, 'r = %.2f, 397 tracts' % t.away.corr(t.np_away), transform=ax.transAxes, va='top', color=INK)
ax.legend(loc='lower right', handletextpad=0.2)
save(fig, 'fig_validation')

# ---- Fig: Facebook ties ---------------------------------------------------------------------------------------------------
sci = pd.read_csv(os.path.join(PROJ, 'Data', 'Facebook Social Connectedness Index', 'derived', 'sci_tract2010_country_kc.csv'),
                  dtype={'tract10': str})
tests = json.load(open(os.path.join(PROJ, 'Data', 'Facebook Social Connectedness Index', 'derived', 'sci_enclave_tests.json')))
sci = sci[sci.tract10.isin(t.index)]
mix = sci.dropna(subset=['residents_born_there']).groupby('country').residents_born_there.sum()
mix = mix[mix > 0]
pi = mix / mix.sum()
s2 = sci[sci.country.isin(pi.index)].copy()
s2['w'] = s2.country.map(pi)
ties = s2.groupby('tract10').apply(lambda d: (d.w * d.sci).sum() / d.w.sum())
fig = plt.figure(figsize=(6.5, 3.3))
ax = fig.add_axes([0.11, 0.15, 0.38, 0.75])
for g in ('enclave', 'mixed', 'native'):
    idx = t.index[t.group == g]
    ax.scatter(100 * t.loc[idx, 'pi'], ties.reindex(idx) / ties[t.index[t.group == 'native']].median(), s=10,
               color=COL[g], edgecolor='white', linewidth=0.3, label=NAME[g], zorder=3)
ax.set_yscale('log')
plain_log(ax.yaxis, [0.5, 1, 2, 4])
ax.set_xlabel('Foreign-born share of residents (%)')
ax.set_ylabel('Friendship ties to immigrants\' origins\n(relative to the median native tract)')
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
ax.legend(loc='upper left', handletextpad=0.2)
panel_letter(ax, 'A', x=-0.16)
ax2 = fig.add_axes([0.63, 0.15, 0.34, 0.75])
names = {'IN': 'India', 'MX': 'Mexico', 'VN': 'Vietnam', 'PH': 'Philippines', 'KR': 'Korea', 'CA': 'Canada',
         'ET': 'Ethiopia', 'UA': 'Ukraine', 'TW': 'Taiwan', 'GB': 'United Kingdom', 'JP': 'Japan', 'RU': 'Russia',
         'SO': 'Somalia', 'DE': 'Germany', 'SV': 'El Salvador'}
rc = pd.Series(tests['rank_corr_sci_vs_pct_born_top15']).sort_values()
yy = np.arange(len(rc))
ax2.hlines(yy, 0, rc.values, color='#c8c8c8', lw=2)
ax2.plot(rc.values, yy, 'o', ms=5, color=INK)
ax2.set_yticks(yy); ax2.set_yticklabels([names[c] for c in rc.index], color=INK)
ax2.set_xlim(0, 0.8); ax2.set_xlabel('Rank correlation across tracts')
ax2.grid(axis='x', color=GRID, lw=0.6); ax2.set_axisbelow(True)
for sp in ('top', 'right', 'left'):
    ax2.spines[sp].set_visible(False)
ax2.tick_params(axis='y', length=0)
panel_letter(ax2, 'B', x=-0.30)
save(fig, 'fig_facebook_ties')
print('ties vs foreign-born share: r(log) = %.3f' % np.corrcoef(t.pi, np.log(ties.reindex(t.index)))[0, 1])
print('shoreline outlines used:', SHORELINE)
