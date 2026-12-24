"""KDE "histograms" for the other constructs (spike, UCA860/CH65, Ixe/Abr, Omi32/germline).

Reads biophy_seq_measurements/other_constructs/flow_data (README there lists every file). Eight panels, each overlaying
replicate 1/2 control and actual KDEs of log10 fluorescence. One PNG + PDF per panel
in figures/kde/, plus qc_summary.csv. Reads flow_data/ only; modifies nothing else.

Run (numpy 1.x env, see HANDOFF env trap):
    /opt/anaconda3/envs/BioPhy-Seq/bin/python plot_kde_other_constructs.py
"""

import glob
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter, MaxNLocator, FixedLocator, NullFormatter
from scipy.stats import gaussian_kde

# ---------------------------------------------------------------- config
HERE = os.path.dirname(os.path.abspath(__file__))
FLOW_DIR = os.path.join(HERE, '..', '..', 'biophy_seq_measurements', 'other_constructs', 'flow_data')
OUT_DIR = os.path.join(HERE, 'tables')   # qc_summary.csv
MAKE_FIGURES = False   # no unpublished renders in this script: all 8 panels are published
PANEL_PREFIX = 'S_Figure_1_'   # published panels: S_Figure_1_<construct>.png/.pdf, written to HERE (the figure folder)

N_GRID = 500
WARN_RATIO = 10.0   # warn if actual median < WARN_RATIO x control median
OUTLINE_LW = 0.5    # set to 0 to turn the outline off

# x-axis limits in log10 units
XLIM_YG = (-1.0, 5.3)
XLIM_SPIKE = (-1.0, 4.5)

# colors by (rep, role)
COLORS = {
    # actuals dark, controls light, so the two roles separate at a glance
    ('r1', 'actual'): '#202020',
    ('r2', 'actual'): '#606060',
    ('r1', 'control'): '#B0B0B0',
    ('r2', 'control'): '#D8D8D8',
}
# draw order: lightest first so the darkest sit on top
DRAW_ORDER = [('r2', 'control'), ('r1', 'control'), ('r2', 'actual'), ('r1', 'actual')]

# canvas (inches)
CANVAS_W, CANVAS_H = 1.0, 1.0
LEFT, RIGHT, TOP, BOTTOM = 0.6, 0.2, 0.2, 0.5


def well_glob(well):
    # e.g. 'B8' -> '*_B8_B08_*.csv'
    row, col = well[0], int(well[1:])
    return f'*_{row}{col}_{row}{col:02d}_*.csv'


def entry(folder, pattern, channel):
    # one input file: folder (under flow_data), glob, and channel selector substring
    return {'folder': folder, 'glob': pattern, 'channel': channel}


def wells(set_dir, rep_dir, ctrl_well, act_well, channel='YG'):
    return {
        'control': entry(f'{set_dir}/{rep_dir}', well_glob(ctrl_well), channel),
        'actual': entry(f'{set_dir}/{rep_dir}', well_glob(act_well), channel),
    }


# per-file channel: 'YG' / 'Blue' / 'ACE2-PE' (case-insensitive substring of column name)
PANELS = {
    'spike_Wuhan-AP01': {
        'xlim': XLIM_SPIKE,
        'r1': {'control': entry('spike/r1', '*pAP01-PE_singles.csv', 'ACE2-PE'),
               'actual': entry('spike/r1', '*pAP01-PE+cc40_singles.csv', 'ACE2-PE')},
        'r2': {'control': entry('spike/r2', '*pAP01-PE_singles.csv', 'ACE2-PE'),
               'actual': entry('spike/r2', '*pAP01-PE+cc40_singles.csv', 'ACE2-PE')},
    },
    'spike_BA1-AP03': {
        'xlim': XLIM_SPIKE,
        'r1': {'control': entry('spike/r1', '*pAP03-PE_singles.csv', 'ACE2-PE'),
               'actual': entry('spike/r1', '*pAP03-PE+cc40_singles.csv', 'ACE2-PE')},
        'r2': {'control': entry('spike/r2', '*pAP03-PE_singles.csv', 'ACE2-PE'),
               'actual': entry('spike/r2', '*pAP03-PE+cc40_singles.csv', 'ACE2-PE')},
    },
    'uca860-ch65_CH65': {
        'xlim': XLIM_YG,
        'r1': wells('uca860-ch65', 'r1', 'A1', 'A8'),
        'r2': wells('uca860-ch65', 'r2', 'A1', 'A8'),
    },
    'uca860-ch65_UCA860': {
        'xlim': XLIM_YG,
        'r1': wells('uca860-ch65', 'r1', 'B1', 'B8'),
        # r2 was run under different file names (Cole confirmed): unlabeled = negative
        # control, ma90_6e12 = actual. For these two files only, use the Blue channel.
        'r2': {'control': entry('uca860-ch65/r2', '*_unlabeled_singles.csv', 'Blue'),
               'actual': entry('uca860-ch65/r2', '*_ma90_6e12_singles.csv', 'Blue')},
    },
    'ixe-abr_Abrilumab': {
        'xlim': XLIM_YG,
        'r1': wells('ixe-abr', 'r1', 'A1', 'A9'),
        # r2 well labels are inverted relative to r1 (A1/B1 bright, A9/B9 dark), so by
        # Cole's decision in r2 well 9 = control and well 1 = actual.
        'r2': wells('ixe-abr', 'r2', 'A9', 'A1'),
    },
    'ixe-abr_Ixekizumab': {
        'xlim': XLIM_YG,
        'r1': wells('ixe-abr', 'r1', 'B1', 'B9'),
        'r2': wells('ixe-abr', 'r2', 'B9', 'B1'),  # swapped, see note above
    },
    'omi32-germline_Omi32': {
        'xlim': XLIM_YG,
        'r1': wells('omi32-germline', 'omi32-germline_ba1_r1', 'E7', 'E1'),
        'r2': wells('omi32-germline', 'omi32-germline_ba1_r2', 'E7', 'E1'),
    },
    'omi32-germline_germline': {
        'xlim': XLIM_YG,
        'r1': wells('omi32-germline', 'omi32-germline_ba1_r1', 'A7', 'A1'),
        'r2': wells('omi32-germline', 'omi32-germline_ba1_r2', 'A7', 'A1'),
    },
}

# ---------------------------------------------------------------- style
plt.rcParams['figure.dpi'] = 100
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial'],
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Arial',
    'mathtext.it': 'Arial:italic',
    'mathtext.bf': 'Arial:bold',
    'pdf.fonttype': 42,
    'axes.linewidth': 0.5,
    'axes.labelsize': 8,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'xtick.direction': 'out',
    'ytick.direction': 'out',
    'xtick.major.size': 2,
    'ytick.major.size': 2,
    'xtick.minor.size': 1.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.minor.width': 0.5,
    'xtick.major.pad': 2,
    'ytick.major.pad': 2,
    'axes.labelpad': 2,
    'axes.grid': False,
})


# ---------------------------------------------------------------- loading
def locate(e):
    # hard fail on missing file or ambiguous glob
    folder = os.path.join(FLOW_DIR, e['folder'])
    hits = sorted(glob.glob(os.path.join(folder, e['glob'])))
    if len(hits) != 1:
        sys.exit(f"FAIL: glob {e['glob']!r} in {e['folder']} matched {len(hits)} files: "
                 f"{[os.path.basename(h) for h in hits]}")
    return hits[0]


def pick_column(path, key):
    cols = pd.read_csv(path, nrows=0).columns
    hits = [c for c in cols if key.lower() in c.lower()]
    if len(hits) != 1:
        sys.exit(f"FAIL: {os.path.basename(path)}: column selector {key!r} matched {hits}")
    return hits[0]


def load(e):
    path = locate(e)
    col = pick_column(path, e['channel'])
    vals = pd.read_csv(path, usecols=[col])[col].to_numpy(dtype=float)
    vals = vals[np.isfinite(vals)]
    n = len(vals)
    pos = vals[vals > 0]
    return {
        'path': path, 'col': col, 'n': n, 'n_drop': n - len(pos),
        'median': float(np.median(vals)),
        'x': np.log10(pos),
    }


# ---------------------------------------------------------------- plotting
def fmt_pow(v, _pos):
    return r'$\mathregular{10^{%d}}$' % int(round(v))


def make_figure(name, panel, data):
    xlo, xhi = panel['xlim']
    grid = np.linspace(xlo, xhi, N_GRID)
    dens = {k: gaussian_kde(data[k]['x'])(grid) for k in data}

    fig_w, fig_h = CANVAS_W + LEFT + RIGHT, CANVAS_H + TOP + BOTTOM
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([LEFT / fig_w, BOTTOM / fig_h, CANVAS_W / fig_w, CANVAS_H / fig_h])

    for k in DRAW_ORDER:
        c = COLORS[k]
        ax.fill_between(grid, 0, dens[k], color=c, alpha=0.5, lw=0)
        if OUTLINE_LW > 0:
            ax.plot(grid, dens[k], color=c, lw=OUTLINE_LW, alpha=1)

    ax.set_xlim(xlo, xhi)
    ymax = max(d.max() for d in dens.values())
    ax.set_ylim(0, ymax * 1.05)
    ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.set_xticks(np.arange(int(np.ceil(xlo)), int(np.floor(xhi)) + 1))
    ax.xaxis.set_major_formatter(FuncFormatter(fmt_pow))
    minors = [d + np.log10(m) for d in range(int(np.floor(xlo)), int(np.ceil(xhi)))
              for m in range(2, 10)]
    ax.xaxis.set_minor_locator(FixedLocator([m for m in minors if xlo <= m <= xhi]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('fluorescence (a.u.)')
    ax.set_ylabel('Density')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)

    out = []
    for ext, kw in (('png', {'dpi': 2000}), ('pdf', {})):
        p = os.path.join(HERE, f"{PANEL_PREFIX}{name.split('_', 1)[1]}.{ext}")
        fig.savefig(p, bbox_inches='tight', transparent=True, pad_inches=0.02, **kw)
        out.append(p)
    plt.close(fig)
    return out


# ---------------------------------------------------------------- main
def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    rows, written, warnings = [], [], []

    for name, panel in PANELS.items():
        xlo, xhi = panel['xlim']
        data = {}
        for rep in ('r1', 'r2'):
            for role in ('control', 'actual'):
                data[(rep, role)] = load(panel[rep][role])

        for rep in ('r1', 'r2'):
            ratio = data[(rep, 'actual')]['median'] / data[(rep, 'control')]['median']
            if ratio < WARN_RATIO:
                warnings.append(f'{name} {rep}: actual/control median ratio {ratio:.2f} < {WARN_RATIO:g}')
            for role in ('control', 'actual'):
                d = data[(rep, role)]
                x = d['x']
                rows.append({
                    'panel': name, 'rep': rep, 'role': role,
                    'file': os.path.basename(d['path']), 'column': d['col'],
                    'n_events': d['n'], 'n_dropped_le0': d['n_drop'],
                    'frac_dropped': d['n_drop'] / d['n'],
                    'median': d['median'],
                    'actual_over_control_median': ratio,
                    # x-limit coverage checks (among events with fluorescence > 0)
                    'p99': float(10 ** np.percentile(x, 99)),
                    'max_log10': float(x.max()),
                    'frac_above_xhi': float((x > xhi).mean()),
                    'frac_below_xlo': float((x < xlo).mean()),
                })
        written += make_figure(name, panel, data)

    qc = pd.DataFrame(rows)
    qc.to_csv(os.path.join(OUT_DIR, 'qc_summary.csv'), index=False)
    written.append(os.path.join(OUT_DIR, 'qc_summary.csv'))

    pd.set_option('display.width', 250, 'display.max_columns', 30, 'display.max_rows', 100)
    print(qc.to_string(index=False, float_format=lambda v: f'{v:.4g}'))
    print()
    for w in warnings:
        print('WARNING:', w)
    if not warnings:
        print('No median-ratio warnings.')
    print('\nFiles written:')
    for p in written:
        print(' ', p)


if __name__ == '__main__':
    main()
