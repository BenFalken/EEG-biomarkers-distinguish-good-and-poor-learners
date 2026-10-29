"""Figures 2-4, sized and encoded for print (APA / Neuropsychology).

Each figure is written as a 600-dpi RGB TIFF (no alpha channel) and a vector PDF. There are no
titles inside the images; captions carry the titles. Figures 3 and 4 are grayscale; Figure 2 uses the
red-blue diverging map of the original figure (sign is carried by hue, so it needs colour reproduction).
"""
import io
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.patches as patches  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from PIL import Image  # noqa: E402

from .constants import FREQS, MONTAGE_DIR, PRIMARY_MEASURES, ROI_ORDER, ROIS, band_mask  # noqa: E402

ONE_COL_IN = 3.25
TWO_COL_IN = 6.875
DPI = 600
MEASURE_LABELS = {'anterior_theta': 'Anterior theta', 'posterior_alpha': 'Posterior alpha',
                  'posterior_gamma': 'Posterior gamma'}
OUTLINED_CELLS = [(('LAI', 'RAI'), 'theta'), (('LPS', 'RPS'), 'alpha'), (('LPS', 'RPS'), 'gamma')]


def _style():
    family = 'Arial' if any(f.name == 'Arial' for f in font_manager.fontManager.ttflist) else 'DejaVu Sans'
    plt.rcParams.update({
        'font.family': family, 'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8,
        'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
        'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.transparent': False,
        'figure.facecolor': 'white', 'axes.facecolor': 'white', 'svg.fonttype': 'none',
    })


def save(fig, out_dir, name):
    """Write <name>.pdf (vector) and <name>.tif (600 dpi, RGB, no alpha). Returns the paths."""
    os.makedirs(out_dir, exist_ok=True)
    pdf = os.path.join(out_dir, f'{name}.pdf')
    tif = os.path.join(out_dir, f'{name}.tif')
    fig.savefig(pdf, facecolor='white', metadata={'CreationDate': None})
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=DPI, facecolor='white')
    buf.seek(0)
    Image.open(buf).convert('RGB').save(tif, dpi=(DPI, DPI), compression='tiff_lzw')
    plt.close(fig)
    return [pdf, tif]


def _sig_marker(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else ''


# ------------------------------------------------------------------------------------------
def _sensor_map(ax):
    el = pd.read_csv(MONTAGE_DIR / 'hydrocel_electrodes_LTP093_ses-0.tsv', sep='\t', encoding='utf-8-sig')
    el = el[el['name'].str.match(r'^E\d+$')]
    el = el[pd.to_numeric(el['x'], errors='coerce').notna()]
    xyz = el[['x', 'y', 'z']].astype(float).to_numpy()
    r = np.linalg.norm(xyz, axis=1)
    theta = np.arccos(np.clip(xyz[:, 2] / r, -1, 1))          # angle from vertex
    phi = np.arctan2(xyz[:, 1], xyz[:, 0])
    px, py = theta * np.cos(phi), theta * np.sin(phi)         # azimuthal equidistant projection
    pos = dict(zip(el['name'], zip(px, py)))
    head_r = np.pi / 2                                       # ear level (90 deg from vertex)
    ax.add_patch(patches.Circle((0, 0), head_r, fill=False, lw=0.6, color='black'))
    ax.plot([-0.15, 0, 0.15], [head_r * 0.995, head_r * 1.1, head_r * 0.995], color='black', lw=0.6)  # nose
    for side in (-1, 1):                                      # ears
        ax.add_patch(patches.Ellipse((side * head_r * 1.03, 0), 0.12, 0.42, fill=False, lw=0.6, color='black'))
    roi_chans = {c for chans in ROIS.values() for c in chans}
    others = [n for n in pos if n not in roi_chans and np.hypot(*pos[n]) < head_r * 1.08]
    ax.scatter([pos[n][0] for n in others], [pos[n][1] for n in others], s=2.5, color='0.55', lw=0)
    style = {'AI': ('o', 'black'), 'AS': ('s', 'white'), 'PS': ('o', 'white'), 'PI': ('s', 'black')}
    for roi in ROI_ORDER:
        marker, face = style[roi[1:]]
        xs = [pos[c][0] for c in ROIS[roi]]
        ys = [pos[c][1] for c in ROIS[roi]]
        ax.scatter(xs, ys, s=12, marker=marker, facecolor=face, edgecolor='black', lw=0.6, zorder=3)
        cx, cy = np.mean(xs), np.mean(ys)
        ang = np.arctan2(cy, cx)
        lx, ly = 1.32 * head_r * np.cos(ang), 1.2 * head_r * np.sin(ang)   # label outside the head
        ax.annotate(roi, (cx, cy), xytext=(lx, ly), ha='center', va='center', fontsize=7,
                    arrowprops=dict(arrowstyle='-', lw=0.4, color='0.35', shrinkA=1, shrinkB=5))
    ax.set_xlim(-head_r * 1.5, head_r * 1.5)
    ax.set_ylim(-head_r * 1.4, head_r * 1.3)
    ax.set_aspect('equal')
    ax.axis('off')
    handles = [plt.Line2D([], [], ls='none', marker=style[k][0], markerfacecolor=style[k][1], markeredgecolor='black',
                          markeredgewidth=0.6, markersize=4, label=lab)
               for k, lab in [('AI', 'Anterior inferior'), ('AS', 'Anterior superior'),
                              ('PS', 'Posterior superior'), ('PI', 'Posterior inferior')]]
    ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, -0.04), ncol=2, frameon=False,
              fontsize=6, handletextpad=0.3, columnspacing=0.8)


def figure2(cells_csv, out_dir):
    """Panel A: ROI electrodes. Panel B: participant-level t for 8 ROIs x 48 frequencies."""
    _style()
    cells = pd.read_csv(cells_csv)
    piv = cells.pivot(index='freq', columns='roi', values='t')[ROI_ORDER].sort_index()
    if not np.allclose(piv.index.to_numpy(), FREQS, rtol=0, atol=1e-9):
        raise ValueError('figure2_cells.csv does not hold the 48 analysis frequencies')
    grid = piv.to_numpy()
    lim = np.ceil(np.nanmax(np.abs(grid)))

    fig = plt.figure(figsize=(TWO_COL_IN, 4.4))
    ax_map = fig.add_axes([0.0, 0.2, 0.38, 0.7])
    ax = fig.add_axes([0.49, 0.11, 0.38, 0.86])
    cax = fig.add_axes([0.90, 0.11, 0.018, 0.86])
    _sensor_map(ax_map)
    fig.text(0.01, 0.97, 'A', fontsize=10, fontweight='bold', va='top')
    fig.text(0.41, 0.97, 'B', fontsize=10, fontweight='bold', va='top')

    # One row per analysed frequency; the grid is log-spaced, so equal-height rows give a log axis.
    row_y = np.arange(FREQS.size)
    norm = matplotlib.colors.Normalize(-lim, lim)
    cmap = plt.get_cmap('RdBu_r')  # as in the original figure: blue = negative, white = 0, red = positive
    ax.pcolormesh(np.arange(len(ROI_ORDER) + 1), np.arange(FREQS.size + 1), grid, cmap=cmap, norm=norm,
                  shading='flat', rasterized=False)
    for rois, band in OUTLINED_CELLS:
        j0, j1 = ROI_ORDER.index(rois[0]), ROI_ORDER.index(rois[1])
        rows = row_y[band_mask(band)]
        ax.add_patch(patches.Rectangle((min(j0, j1), rows.min()), abs(j1 - j0) + 1, rows.max() - rows.min() + 1,
                                       fill=False, edgecolor='black', lw=1.2, zorder=5,
                                       path_effects=[pe.withStroke(linewidth=2.6, foreground='white')]))
    ax.set_xlim(0, len(ROI_ORDER))
    ax.set_ylim(0, row_y.max() + 1)
    ax.set_xticks(np.arange(len(ROI_ORDER)) + 0.5, ROI_ORDER)
    ticks = [2, 4, 8, 16, 32, 64, 128]
    ax.set_yticks(np.interp(np.log2(ticks), np.log2(FREQS), row_y) + 0.5, [str(t) for t in ticks])
    ax.set_xlabel('Region of interest')
    ax.set_ylabel('Frequency (Hz)')
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label('t', rotation=0, labelpad=6)
    cb.outline.set_linewidth(0.5)
    return save(fig, out_dir, 'Figure_2'), {'color_limit_abs_t': float(lim)}


def figure3(quartiles, out_dir):
    """quartiles: {measure: {'quartiles': [...], 'best_fit_line': {...}}} from results.json (A4)."""
    _style()
    fig, axes = plt.subplots(1, 3, figsize=(TWO_COL_IN, 2.3), sharey=True)
    lo = min(q['ci95_low'] for m in quartiles.values() for q in m['quartiles'])
    hi = max(q['ci95_high'] for m in quartiles.values() for q in m['quartiles'])
    pad = 0.08 * (hi - lo)
    for ax, measure in zip(axes, PRIMARY_MEASURES):
        q = pd.DataFrame(quartiles[measure]['quartiles']).sort_values('Quartile')
        x = q['Quartile'].to_numpy()
        ax.bar(x, q['mean_t'], width=0.65, color='0.72', edgecolor='black', lw=0.5, zorder=2)
        ax.errorbar(x, q['mean_t'], yerr=[q['mean_t'] - q['ci95_low'], q['ci95_high'] - q['mean_t']],
                    fmt='none', ecolor='black', elinewidth=0.7, capsize=2, capthick=0.7, zorder=3)
        line = quartiles[measure]['best_fit_line']
        xf = np.array([0.6, 4.4])
        ax.plot(xf, line['intercept'] + line['slope'] * xf, color='black', ls=':', lw=1.0, zorder=4)
        ax.axhline(0, color='black', lw=0.5, zorder=1)
        ax.set_xticks(x, [f'Q{i}' for i in x])
        ax.set_xlim(0.4, 4.6)
        ax.set_ylim(min(lo - pad, 0), max(hi + pad, 0))
        ax.set_title(MEASURE_LABELS[measure], fontsize=8)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_ylabel('Participant-level SME (mean t)')
    axes[1].set_xlabel('Recall-performance quartile (Q1 = lowest, Q4 = highest)')
    fig.tight_layout(w_pad=1.2)
    return save(fig, out_dir, 'Figure_3')


def figure4(a5, out_dir):
    """a5: {measure: {'r', 'ci95_low', 'ci95_high', 'p_fdr'}} from results.json."""
    _style()
    fig, ax = plt.subplots(figsize=(ONE_COL_IN, 2.5))
    measures = list(PRIMARY_MEASURES)
    r = np.array([a5[m]['r'] for m in measures])
    lo = np.array([a5[m]['ci95_low'] for m in measures])
    hi = np.array([a5[m]['ci95_high'] for m in measures])
    x = np.arange(len(measures))
    ax.bar(x, r, width=0.6, color='0.72', edgecolor='black', lw=0.5, zorder=2)
    ax.errorbar(x, r, yerr=[r - lo, hi - r], fmt='none', ecolor='black', elinewidth=0.7, capsize=2, capthick=0.7, zorder=3)
    span = max(0.5, np.ceil(max(np.abs(lo).max(), np.abs(hi).max()) * 4 + 0.5) / 4)
    for i, m in enumerate(measures):
        mark = _sig_marker(a5[m]['p_fdr'])
        if mark:  # just beyond the CI end farther from zero
            y, va = (lo[i] - 0.02, 'top') if r[i] < 0 else (hi[i] + 0.02, 'bottom')
            ax.text(i, y, mark, ha='center', va=va, fontsize=9)
    ax.axhline(0, color='black', lw=0.5, zorder=1)
    ax.set_xticks(x, [MEASURE_LABELS[m].replace(' ', '\n') for m in measures])
    ax.set_ylabel('Correlation with recall (r)')
    ax.set_ylim(-span, span)
    ax.set_yticks(np.arange(-span, span + 1e-9, 0.25))
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    return save(fig, out_dir, 'Figure_4')


def check_image(path):
    """Return (ok, details) for the journal requirements on a TIFF."""
    with Image.open(path) as im:
        dpi = [float(d) for d in im.info.get('dpi', (0, 0))]
        w_in = im.size[0] / dpi[0] if dpi[0] else float('nan')
        print_width = min(abs(w_in - ONE_COL_IN), abs(w_in - TWO_COL_IN)) < 0.02
        ok = bool(im.mode == 'RGB' and min(dpi) >= 300 and print_width)
        return ok, {'mode': im.mode, 'dpi': [round(d) for d in dpi], 'width_in': round(w_in, 3),
                    'height_in': round(im.size[1] / dpi[1], 3) if dpi[1] else None}
