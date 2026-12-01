#!/usr/bin/env python3
"""Fixed-reference site character on the original SCF grid, not dense fat bands.

Uses complete 1-meV cluster averages from analyze_frontier_mulliken.py. Lines
join stored calculations only; state indices are energy-ordered, not adiabatic
wavefunction labels. Disjoint site classes follow the zero-state carbon graph.
"""
from pathlib import Path
import io
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parents[1]
FRAME_WIDTH = 1.15
TICK_WIDTH = 1.05
TICK_LENGTH = 4.0
TICK_LABEL_SIZE = 8.5
TITLE_SIZE = 8.0
Y_LABEL_PAD = 1.5
EXPORT_DPI = 600
PANEL_GAP_X = 0.08
PANEL_GAP_Y = 0.18

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 8.5,
    'axes.labelsize': 8.5, 'axes.titlesize': TITLE_SIZE,
    'xtick.labelsize': TICK_LABEL_SIZE, 'ytick.labelsize': TICK_LABEL_SIZE,
    'axes.spines.top': True, 'axes.spines.right': True,
    'axes.linewidth': FRAME_WIDTH, 'axes.labelpad': Y_LABEL_PAD,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
    'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'savefig.facecolor': 'white',
})

def style_axes(ax):
    ax.set_facecolor('white')
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(FRAME_WIDTH)
        spine.set_color('#26323B')
    ax.tick_params(axis='both', which='major', direction='in',
                   top=True, right=True, width=TICK_WIDTH,
                   length=TICK_LENGTH, pad=3)


COLORS = ['#087F8C', '#C16C31', '#7262A3', '#39834C', '#8B929B']
LABELS = ['6–8–8 interior', '4–6–8 interior', 'Other degree-3 carbon',
          'Degree-2 carbon edge', 'Hydrogen']
ROLES = ['SCF_n_max', 'Z_n', 'Gamma_np1']
ROW_LABELS = [r'SCF maximum of band $n$', r'Fixed $Z$, band $n$',
              r'Fixed $\Gamma$, band $n+1$']


def classes(d):
    """Aggregate mutually exclusive reference classes into five plotted groups."""
    cols = [c for c in d.columns if c.startswith('siteclass_')]
    names = [['siteclass_C_degree3_r4x0_r6x1_r8x2'],
             ['siteclass_C_degree3_r4x1_r6x1_r8x1'],
             [c for c in cols if 'C_degree3' in c and c not in
              ['siteclass_C_degree3_r4x0_r6x1_r8x2',
               'siteclass_C_degree3_r4x1_r6x1_r8x1']],
             [c for c in cols if 'C_degree2' in c], ['siteclass_H']]
    y = np.array([d.reindex(columns=cs, fill_value=0).fillna(0).sum(axis=1)
                  for cs in names])
    assert np.max(abs(y.sum(axis=0)-d.state_sum_total.to_numpy())) < 1e-10
    return y


def main():
    d = pd.read_csv(BASE/'data/mulliken_extrema.csv', low_memory=False)
    d = d[(d.character_variant == 'cluster1meV') & (d.system == 'ribbons')
          & (d.magnitude_pct <= 14)]
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 7.3), sharex='col', sharey=True)
    fig.subplots_adjust(left=.10, right=.985, bottom=.16, top=.87,
                        hspace=PANEL_GAP_Y, wspace=PANEL_GAP_X)
    specs = [('armchair', 'strain', 10, 'Armchair ribbon: tension'),
             ('zigzag', 'compression', 7, 'Zigzag ribbon: compression')]
    for col, (orientation, mode, peak, title) in enumerate(specs):
        g = d[(d.orientation == orientation) & (d['mode'] == mode)]
        px = float(g[g.magnitude_pct == peak].actual_strain_pct.iloc[0])
        for row, role in enumerate(ROLES):
            ax = axes[row, col]
            z = g[g.role == role].sort_values('magnitude_pct')
            assert len(z) == 15 and set(z.magnitude_pct) == set(range(15))
            assert z.source_validated.all() and z.degenerate_1meV_complete_in_cache.all()
            x = z.actual_strain_pct.to_numpy()
            for c, values in zip(COLORS, classes(z)):
                ax.plot(x, values, '-o', color=c, lw=1.1, markersize=3,
                        markeredgewidth=.3, markeredgecolor='white', zorder=3)
            ax.axvline(px, color='#12263F', ls=':', lw=.8, zorder=1)
            ax.set_ylim(-.04, 1.06)
            ax.set_yticks([0, .25, .5, .75, 1])
            style_axes(ax)
            ax.set_title(f'({chr(97+row*2+col)})  {ROW_LABELS[row]}',
                         loc='left', fontsize=TITLE_SIZE, fontweight='normal',
                         color='black', pad=6)
            if col == 0:
                ax.set_ylabel('Signed Mulliken contribution')
            if row == 2:
                ax.set_xlabel('Strain (%)')
            if col == 0:
                ax.set_xlim(-.5, 14.4); ax.set_xticks([0, 4, 8, 12])
            else:
                # Increasing loading magnitude proceeds left to right in both columns.
                ax.set_xlim(.5, -15.2); ax.set_xticks([0, -4, -8, -12])
        axes[0, col].text(.5, 1.29, title, transform=axes[0, col].transAxes,
                          ha='center', fontsize=9, fontweight='normal', color='black')
    axes[0, 0].text(.19, .68, r'$\Gamma$', transform=axes[0, 0].transAxes,
                    fontsize=11, color='#12263F')
    axes[0, 0].text(.86, .68, r'$Z$', transform=axes[0, 0].transAxes,
                    fontsize=11, color='#12263F')
    handles = [Line2D([0], [0], color=c, lw=1.5, marker='o', ms=3)
               for c in COLORS]
    fig.legend(handles, LABELS, loc='lower center', bbox_to_anchor=(.5, .055),
               frameon=False, ncol=3, columnspacing=1.5, handlelength=1.8,
               fontsize=8.2)
    fig.text(.5, .027,
        'Complete 1 meV cluster averages on the 24-point SCF grid; dotted lines mark the path-gap peaks.',
        ha='center', fontsize=8, color='#12263F')
    fig.text(.5, .009,
        'Nominal loading 0–14%. Site classes are fixed at zero strain; lines join stored calculations.',
        ha='center', fontsize=8, color='#12263F')
    (BASE/'figures').mkdir(parents=True, exist_ok=True)
    for ext in ['pdf', 'png', 'jpg']:
        buf = io.BytesIO()
        opts = {'format': ext, 'facecolor': 'white', 'bbox_inches': 'tight'}
        if ext != 'pdf':
            opts['dpi'] = EXPORT_DPI
        if ext == 'jpg':
            opts['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
        fig.savefig(buf, **opts)
        p = BASE/'figures'/f'mulliken_character_sweeps_v2.{ext}'
        tmp = p.with_suffix(p.suffix+'.tmp'); tmp.write_bytes(buf.getvalue()); tmp.replace(p)
    plt.close(fig)


if __name__ == '__main__':
    main()
