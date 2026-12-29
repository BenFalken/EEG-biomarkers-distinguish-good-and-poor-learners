"""Manuscript Figures 2-4 (grayscale), drawn from the saved R statistics.

Inputs:
    data/r_statistics/sme_grouplevel_adj_tstat.json   Figure 2 (8 ROIs x 48 frequencies, t)
    data/r_statistics/sme_quartile_data.json          Figure 3 (t per recall quartile)
    data/r_statistics/sme_deviation_barplot_data.csv  Figure 4 (r, r_se, significance)
    data/figure2_head_inset.png                       Figure 2 ROI head drawing

Run:  python -m pipeline.paper_figures      (or: python run_all.py --stages figures)
Writes figures/Figure_{2,3,4}.{png,pdf,tif}.
"""
import io
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.patches as patches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from PIL import Image  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STATS = os.path.join(ROOT, 'data', 'r_statistics')
OUT = os.path.join(ROOT, 'figures')

# Gray replacements for the original seaborn "deep" blue / orange / green.
GRAYS = {'Theta': '#1a1a1a', 'Alpha': '#5c5c5c', 'Gamma': '#9a9a9a'}

# seaborn.set_style("white") as used by the original Figure 4 script (seaborn is not required).
SNS_WHITE = {
    'axes.facecolor': 'white', 'axes.edgecolor': '.15', 'axes.grid': False, 'axes.axisbelow': True,
    'axes.labelcolor': '.15', 'figure.facecolor': 'white', 'text.color': '.15',
    'xtick.color': '.15', 'ytick.color': '.15', 'xtick.direction': 'out', 'ytick.direction': 'out',
    'xtick.bottom': False, 'ytick.left': False, 'xtick.top': False, 'ytick.right': False,
    'lines.solid_capstyle': 'round', 'patch.edgecolor': 'w', 'patch.force_edgecolor': True,
    'font.family': ['sans-serif'],
    'font.sans-serif': ['Arial', 'DejaVu Sans', 'Liberation Sans', 'Bitstream Vera Sans', 'sans-serif'],
    'axes.spines.left': True, 'axes.spines.bottom': True,
    'axes.spines.right': True, 'axes.spines.top': True,
}


def save(fig, name, png_dpi, **kw):
    os.makedirs(OUT, exist_ok=True)
    paths = []
    for ext, dpi in (('png', png_dpi), ('pdf', None)):
        p = os.path.join(OUT, f'{name}.{ext}')
        fig.savefig(p, dpi=dpi, facecolor='white', **kw)
        paths.append(p)
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=600, facecolor='white', **kw)
    buf.seek(0)
    tif = os.path.join(OUT, f'{name}.tif')
    Image.open(buf).convert('L').save(tif, dpi=(600, 600), compression='tiff_lzw')
    paths.append(tif)
    plt.close(fig)
    return paths


# ------------------------------------------------------------------------------------------
def figure_2():
    roi_order = ['LAI', 'RAI', 'LAS', 'RAS', 'LPS', 'RPS', 'LPI', 'RPI']
    d = pd.DataFrame(json.load(open(os.path.join(STATS, 'sme_grouplevel_adj_tstat.json'))))
    d[['roi', 'freq']] = d['Band'].str.split('_', expand=True)
    d['freq'] = d['freq'].astype(float)
    grid = d.pivot(index='freq', columns='roi', values='t_adj').sort_index()[roi_order]
    freqs = grid.index.values
    n_f = len(freqs)

    with plt.rc_context(plt.rcParamsDefault):
        plt.rcParams['font.family'] = 'DejaVu Sans'
        # Original: 1440 x 1460 px at 288 effective dpi; axes placed at the same pixel positions.
        W, H = 1440, 1460
        fig = plt.figure(figsize=(W / 288, H / 288))

        def rect(x0, y0, x1, y1):  # pixel box (top-left origin) -> figure fraction
            return [x0 / W, 1 - y1 / H, (x1 - x0) / W, (y1 - y0) / H]

        head = Image.open(os.path.join(ROOT, 'data', 'figure2_head_inset.png'))
        hax = fig.add_axes(rect(440, 40, 440 + head.width, 40 + head.height))
        hax.imshow(np.asarray(head), cmap='gray', vmin=0, vmax=255, interpolation='lanczos')
        hax.axis('off')

        ax = fig.add_axes(rect(223, 397, 1215, 1322))
        im = ax.imshow(grid.values, origin='lower', aspect='auto', cmap='gray', vmin=-5, vmax=5,
                       interpolation='nearest', extent=(-0.5, 7.5, -0.5, n_f - 0.5))
        ticks = [2, 4, 8, 16, 32, 64, 128]
        ax.set_yticks([(np.log2(t) - 1) * (n_f - 1) / 6 - 0.5 for t in ticks])
        ax.set_yticklabels([str(t) for t in ticks])
        ax.set_xticks(range(8))
        ax.set_xticklabels(roi_order)
        ax.set_ylabel('Frequency (Hz)')
        ax.set_xlabel('Region of Interest')
        ax.set_title('Group-Level SME', fontsize=14, fontweight='bold')

        def fidx(lo, hi):
            idx = np.where((freqs >= lo) & (freqs <= hi))[0]
            return idx.min(), idx.max()

        boxes = [((0, 1), fidx(3, 5)), ((4, 5), fidx(10, 12)), ((4, 5), fidx(40, 128))]
        for (c0, c1), (r0, r1) in boxes:
            xy, w, h = (c0 - 0.5, r0 - 0.5), c1 - c0 + 1, r1 - r0 + 1
            ax.add_patch(patches.Rectangle(xy, w, h, fill=False, ec='white', lw=5, zorder=3, clip_on=False))
            ax.add_patch(patches.Rectangle(xy, w, h, fill=False, ec='black', lw=2.5, zorder=4, clip_on=False))

        cax = fig.add_axes(rect(1277, 397, 1323, 1322))
        cb = fig.colorbar(im, cax=cax)
        cb.set_ticks([-4, -2, 0, 2, 4])
        return save(fig, 'Figure_2', png_dpi=288)


# ------------------------------------------------------------------------------------------
def figure_3():
    q = pd.DataFrame(json.load(open(os.path.join(STATS, 'sme_quartile_data.json'))))
    panels = [('Theta', 'Anterior Theta'), ('Alpha', 'Posterior Alpha'), ('Gamma', 'Posterior Gamma')]
    with plt.rc_context(plt.rcParamsDefault):
        fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
        for ax, (band, title) in zip(axes, panels):
            s = q[q['Band'] == band].sort_values('Quartile')
            x = np.arange(len(s))
            col = GRAYS[band]
            ax.bar(x, s['t_stat'], width=0.8, color=col, alpha=0.5, zorder=2)
            slope, icpt = np.polyfit(x, s['t_stat'].values, 1)
            xl = np.array([-0.5, len(s) - 0.5])
            ax.plot(xl, icpt + slope * xl, ls=':', lw=2, color=col, zorder=3)
            ax.axhline(0, color='black', lw=0.6, ls=':', zorder=1)
            ax.set_xticks(x)
            ax.set_xticklabels(s['Quartile_Label'])
            ax.set_xlabel('Quartile (Q1 = lowest, Q4 = highest)', fontsize=9)
            ax.set_title(title, fontsize=13, fontweight='bold', color=col)
            ax.spines[['top', 'right']].set_visible(False)
        axes[0].set_ylim(-7.5, 7.5)
        axes[0].yaxis.set_major_locator(ticker.MultipleLocator(5))
        axes[0].yaxis.set_major_formatter(ticker.FormatStrFormatter('%.1f'))
        axes[0].set_ylabel('t statistic (SME vs 0)')
        fig.suptitle('Subject-Level SME by Recall Accuracy Quartile', fontsize=14, fontweight='bold')
        fig.tight_layout()
        return save(fig, 'Figure_3', png_dpi=300, bbox_inches='tight')


# ------------------------------------------------------------------------------------------
def figure_4():
    # Mirrors "LMEs ltpFR2/graph_it_paper.py", colours replaced with grays.
    df = pd.read_csv(os.path.join(STATS, 'sme_deviation_barplot_data.csv'))
    order = ['AI_Theta', 'PS_Alpha', 'PS_Gamma']
    colors = {b: GRAYS[b.split('_')[1]] for b in order}
    df['Band'] = pd.Categorical(df['Band'], categories=order, ordered=True)
    df = df.sort_values('Band').reset_index(drop=True)

    with plt.rc_context(plt.rcParamsDefault):
        plt.rcParams.update(SNS_WHITE)
        fig, ax = plt.subplots(figsize=(5.2, 5))
        ax.bar(range(len(df)), df['r'], color=[colors[b] for b in df['Band']],
               edgecolor='none', linewidth=0, alpha=0.5, zorder=2)
        for i, row in enumerate(df.itertuples()):
            ax.errorbar(i, row.r, yerr=row.r_se, fmt='none', ecolor=colors[row.Band],
                        elinewidth=1.8, capsize=0, alpha=1.0, zorder=3)
            ax.text(i, row.r + row.r_se + 0.02, row.sig, ha='center', va='bottom', fontsize=13,
                    fontweight='bold', color=colors[row.Band])
        ax.axhline(0, color='black', linewidth=0.6, linestyle='dotted')
        ax.set_ylabel('Correlation coefficient (r)', fontsize=10)
        ax.set_yticks([-0.5, 0, 0.5])
        ax.set_ylim([-0.5, 0.5])
        ax.set_xticks(np.arange(3))
        ax.set_xticklabels(['Anterior\nTheta', 'Posterior\nAlpha', 'Posterior\nGamma'], fontsize=10)
        ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%.2f'))
        ax.set_title('Power Variability Predicts Recall Performance', fontsize=14, fontweight='bold')
        ax.spines[['top', 'right']].set_visible(False)
        plt.tight_layout()
        return save(fig, 'Figure_4', png_dpi=300, bbox_inches='tight')


def main():
    for f in (figure_2, figure_3, figure_4):
        for p in f():
            print(os.path.relpath(p, ROOT))


if __name__ == '__main__':
    main()
