"""fig_ping_times_rev40.py - S2 Appendix, Fig B: pings by local time of day and day of the week.
Revision 40 (review 7): panel A leaves out the same holidays as the periods of the day and week (Thanksgiving and the
day after, December 24, 25, and 31, January 1, and Martin Luther King Jr. Day), and the days are told apart by gray
levels and line styles rather than the blue and orange of the tract types.

Run:  python3 fig_ping_times_rev40.py PINGS_BY_LOCAL_TIME_CSV OUT_DIR
  PINGS_BY_LOCAL_TIME_CSV  from ping_times.py combine (local date, weekday, 10-minute interval, pings)
Days used: complete local days only (the first and last dates of the data are partial), without the day daylight
saving time ended (2018-11-04, 25 hours long) and without the holidays listed above.
Writes OUT_DIR/fig_ping_times.pdf and .png. Needs numpy, pandas and matplotlib.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))), os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
import plosfig
plosfig.style()
plt.rcParams.update({'font.size': 8, 'font.size': 8, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.titlecolor': INK, 'axes.titlesize': 8.5,
                     'axes.titlelocation': 'left', 'legend.frameon': False})
DROP = {'2018-10-31', '2018-11-04', '2018-11-22', '2018-11-23', '2018-12-24', '2018-12-25', '2018-12-31',
        '2019-01-01', '2019-01-21', '2019-01-30'}
WEEKDAYS = ['Monday', 'Tuesday', 'Wednesday', 'Thursday', 'Friday']


def main(path, out):
    P = pd.read_csv(path)
    daily = P.groupby(['local_date', 'weekday'], as_index=False).pings.sum()
    P = P[~P.local_date.isin(DROP)]
    x = (np.arange(144) * 10 + 5) / 60.0                                 # interval midpoints, hours
    mean = lambda days: P[P.weekday.isin(days)].groupby('interval_start').pings.mean().values / 1e3
    ndays = P.groupby('weekday').local_date.nunique()

    fig = plt.figure(figsize=(6.5, 2.75))
    ax = fig.add_axes([0.075, 0.16, 0.58, 0.72])
    for d in WEEKDAYS:
        ax.plot(x, mean([d]), color=AXIS, lw=0.7, zorder=1)
    series = [('Monday to Friday', mean(WEEKDAYS), INK, '-'), ('Saturday', mean(['Saturday']), '#8a8a8a', '-'),
              ('Sunday', mean(['Sunday']), INK, (0, (3, 1.5)))]
    for lab, y, c, ls in series:
        ax.plot(x, y, color=c, lw=1.6, ls=ls, zorder=3, label=lab, solid_capstyle='round')
    ax.set_xlim(0, 24); ax.set_xticks(range(0, 25, 3))
    ax.set_xticklabels(['0', '3', '6', '9', '12', '15', '18', '21', '24'])
    ax.set_xlabel('Hour of the day (Pacific time)')
    ax.set_ylabel('Pings per 10 minutes (thousands)')
    ax.set_ylim(0, None)
    ax.grid(axis='y', color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=2.5, width=0.6)
    h, l = ax.get_legend_handles_labels()
    from matplotlib.lines import Line2D
    h.append(Line2D([0], [0], color=AXIS, lw=0.7)); l.append('Each weekday')
    ax.legend(h, l, loc='lower right', fontsize=7.6, handlelength=1.8, borderaxespad=0.3, labelcolor=INK)
    fig.text(0.005, 0.93, 'A', fontsize=11, fontweight='bold', color=INK, va='baseline')
    fig.text(0.035, 0.93, 'Mean pings in each 10-minute interval, by day of the week', fontsize=8.5, color=INK,
             va='baseline')

    bx = fig.add_axes([0.745, 0.16, 0.24, 0.72])
    daily['date'] = pd.to_datetime(daily.local_date)
    full = daily[~daily.local_date.isin({'2018-10-31', '2019-01-30'})]
    we = full.weekday.isin(['Saturday', 'Sunday'])
    bx.plot(full.date, full.pings / 1e6, color=AXIS, lw=0.8, zorder=1)
    bx.plot(full.date[~we], full.pings[~we] / 1e6, 'o', ms=2.6, color=INK, zorder=2, label='Monday to Friday')
    bx.plot(full.date[we], full.pings[we] / 1e6, 'o', ms=2.8, mfc='white', mec=INK, mew=0.7, zorder=2,
            label='Saturday or Sunday')
    bx.set_ylim(0, None)
    bx.set_ylabel('Pings per day (millions)')
    ticks = pd.to_datetime(['2018-11-01', '2018-12-01', '2019-01-01'])
    bx.set_xticks(ticks); bx.set_xticklabels(['Nov', 'Dec', 'Jan'])
    bx.grid(axis='y', color=GRID, lw=0.6); bx.set_axisbelow(True)
    for s in ('top', 'right'):
        bx.spines[s].set_visible(False)
    bx.tick_params(length=2.5, width=0.6)
    bx.legend(loc='lower left', fontsize=7.2, handlelength=1.0, borderaxespad=0.2, labelcolor=INK)
    fig.text(0.675, 0.93, 'B', fontsize=11, fontweight='bold', color=INK, va='baseline')
    fig.text(0.705, 0.93, 'Pings per day', fontsize=8.5, color=INK, va='baseline')
    os.makedirs(out, exist_ok=True)
    plosfig.finish(fig, out, 'fig_ping_times')
    plt.close(fig)

    # numbers for the text
    wk, sa, su = (s_[1] for s_ in series)
    hr = lambda y: '%02d:%02d' % divmod(int(np.argmax(y)) * 10, 60)
    am, pm = slice(0, 72), slice(72, 144)
    print('days used per weekday:', dict(ndays))
    print('weekday: morning peak %s (%.0f), evening peak %s (%.0f), minimum %s (%.0f), mean %.0f thousand' % (
        hr(np.where(np.arange(144) < 72, wk, -1)), wk[am].max(), '%02d:%02d' % divmod((72 + int(np.argmax(wk[pm]))) * 10, 60),
        wk[pm].max(), '%02d:%02d' % divmod(int(np.argmin(wk)) * 10, 60), wk.min(), wk.mean()))
    for lab, y in (('saturday', sa), ('sunday', su)):
        print('%s: max %s (%.0f), min %s (%.0f), mean %.0f' % (lab, hr(y), y.max(), '%02d:%02d' % divmod(int(np.argmin(y)) * 10, 60),
                                                              y.min(), y.mean()))
    print('correlation of profiles: weekday-saturday %.3f, weekday-sunday %.3f, saturday-sunday %.3f' % (
        np.corrcoef(wk, sa)[0, 1], np.corrcoef(wk, su)[0, 1], np.corrcoef(sa, su)[0, 1]))
    print('daily pings (millions): first week mean %.2f, last week mean %.2f, min %.2f on %s, max %.2f on %s' % (
        full.pings.iloc[:7].mean() / 1e6, full.pings.iloc[-7:].mean() / 1e6, full.pings.min() / 1e6,
        full.local_date.iloc[int(np.argmin(full.pings.values))], full.pings.max() / 1e6,
        full.local_date.iloc[int(np.argmax(full.pings.values))]))
    print('total pings in the file: %d' % P.pings.sum(), '| all days: %d' % daily.pings.sum())


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
