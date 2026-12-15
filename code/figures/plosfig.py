"""plosfig.py - shared style for the figures of the PLOS ONE manuscript.

PLOS asks for Arial, Times or Symbol at 8-12 pt at the size the figure is printed. Liberation Sans has the metrics
of Arial and is used where Arial is not installed. finish() raises every text of a figure to at least 8 pt and caps it
at 12 pt, sets the family, and writes PDF (for the LaTeX draft), PNG (300 dpi) and TIFF (600 dpi, LZW).
"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.text import Text

FAMILY = 'Arial' if any(f.name == 'Arial' for f in font_manager.fontManager.ttflist) else 'Liberation Sans'
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
# Tract types are ordered by their foreign-born share (top quartile, middle half, bottom quartile), so they get an ordered,
# diverging scheme: blue for enclave tracts, a neutral gray for mixed tracts, orange for native tracts. COL is for lines and
# markers, FILL for areas (maps, bars), EDGE outlines light markers. Checked for color-vision deficiency (adjacent CVD
# Delta E >= 12.7 for COL, >= 23.8 for FILL); the gray midpoint is neutral by design.
COL = {'enclave': '#08519c', 'mixed': '#8a8a8a', 'native': '#c55a11'}
FILL = {'enclave': '#08519c', 'mixed': '#c6c6c6', 'native': '#c55a11'}
EDGE = {'enclave': 'white', 'mixed': '#4d4d4d', 'native': 'white'}
NAME = {'enclave': 'Enclave', 'mixed': 'Mixed', 'native': 'Native'}
TYPES = ['enclave', 'mixed', 'native']
MAX_WIDTH_IN = 6.5


def style():
    plt.rcParams.update({'font.family': FAMILY, 'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8,
                         'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8, 'pdf.fonttype': 42,
                         'ps.fonttype': 42, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'xtick.color': INK2,
                         'ytick.color': INK2, 'axes.titlecolor': INK, 'legend.frameon': False,
                         'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})


def finish(fig, out_dir, name, min_pt=8.0, max_pt=12.0, tiff=True):
    w, h = fig.get_size_inches()
    assert w <= MAX_WIDTH_IN + 1e-6, (name, w)
    for t in fig.findobj(Text):
        if not t.get_text():
            continue
        s = t.get_fontsize()
        if s < min_pt or s > max_pt:
            t.set_fontsize(min(max(s, min_pt), max_pt))
        t.set_fontfamily(FAMILY)
    os.makedirs(out_dir, exist_ok=True)
    fig.savefig(os.path.join(out_dir, name + '.pdf'), facecolor='white')
    fig.savefig(os.path.join(out_dir, name + '.png'), facecolor='white', dpi=300)
    if tiff:
        fig.savefig(os.path.join(out_dir, name + '.tif'), facecolor='white', dpi=600,
                    pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print('saved', name, '%.2f x %.2f in' % (w, h))
