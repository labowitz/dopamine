#!/usr/bin/env python3
"""
panel_4bD_drd2_WT_AC6only.py — 2-sub-panel DRD2 figure showing the two
DRD2+FSK conditions with sufficient replicate counts (WT and AC6 only),
with data + 2-ε model curves per PE-A bin.

Why these two conditions only:
    DRD2+FSK plates run on 4 dates (WT) and 2 dates (AC6 only, with 3
    same-day biological replicates on day 1). The other AC6-present
    conditions (ΔAC9 with n=1 date, ΔAC7 with n=2 dates and a single well
    per dose) cannot support honest error bars. They still feed the global
    2-ε fit, but are not displayed here.

FSK-drift correction recipe (canonical, v5b — see phase_a_loaders.py):
    per-(date, row) linear α + β·col fit over cols 1-6 of the per-well
    low-PE-A anchor; col 7 (highest dose, last well in row) is rescaled
    by its own per-well anchor because by that point FSK has reached
    plateau and there is no drift left to correct.

Layout: two sub-panels at panel-c per-subpanel dimensions
(2.44 cm × 4.04 cm saved bbox each), DRD2-blue background tint, shared
viridis PE-A encoding, sharey across both panels, R² annotation per panel.

Output:
    panel_d_DRD2_doseresponse/panel_4bD_drd2_WT_AC6only.{png,svg,pdf}
"""
from __future__ import annotations
import sys, json
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.transforms import Bbox

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent
DATA = PANEL / 'data'
sys.path.insert(0, str(HERE))
import figure_style as fs
fs.apply_style()
from fit_panel_d_gi import fractions
from fit_panel_d_gi_2eps import predict_2eps

# ── Layout: per-subpanel dims locked to panel c ──────────────────────────────
PANEL_C_FIGSIZE_H_CM = 5.0
LM, RM, TM, BM = 0.06, 0.94, 0.78, 0.22
WSPACE = 0.18
PANEL_C_SUBPANEL_W_CM = (9.3 * (RM - LM)) / (3 + 2 * WSPACE)   # = 2.44 cm
N_PANELS = 2
FIGSIZE_W_CM = (N_PANELS * PANEL_C_SUBPANEL_W_CM
                + (N_PANELS - 1) * WSPACE * PANEL_C_SUBPANEL_W_CM) / (RM - LM)

LEFT_MARGIN_CM = 1.0
DPI_PNG = 600
PEA_MIN_OVERLAY = 400.0

CONDS = [
    ('WT (siNT)',          'WT',         '(siNT)'),
    ('AC6 only (siAC7+9)', 'AC6 only',   '(ΔAC7+9)'),
]

def get_drd2(cache, cond):
    return {
        'medians':     cache[f'{cond}__medians'],
        'sems':        cache[f'{cond}__sems'],
        'mask':        cache[f'{cond}__mask'],
        'pea_centres': cache[f'{cond}__pea_centres'],
        'conc':        cache[f'{cond}__conc'],
    }

def fmt_dose(ax, conc):
    real = np.array([c for c in conc if c > 0]); real.sort()
    z = real.min() / 10.0
    ax.set_xscale('log')
    ax.set_xticks([z] + real.tolist())
    ax.set_xticklabels(['0'] + [f'{int(np.floor(np.log10(c)))}' for c in real],
                       fontsize=fs.FONT_SIZE - 1)
    ax.minorticks_off()
    ax.set_xlim(z * 0.5, real.max() * 3)
    return z, real

def plot_one(ax, cache, cond, label, sub, fit_p, r2_per_cond):
    """One sub-panel: PE-A-binned data + 2-ε model curves, viridis colormap."""
    bg = tuple(0.08 * c + 0.92 for c in mcolors.to_rgb(fs.COLOR_GI))
    ax.set_facecolor(bg)
    ext = get_drd2(cache, cond)
    med = ext['medians']; sems = ext['sems']; mask = ext['mask']
    pea = ext['pea_centres']; conc = ext['conc']
    z, real = fmt_dose(ax, conc)
    ax.axhline(1.0, color='#666', lw=0.5, ls='--', alpha=0.85, zorder=1)

    bin_keep = np.where(pea >= PEA_MIN_OVERLAY)[0]
    pea_used = pea[bin_keep]
    norm_color = mcolors.LogNorm(vmin=pea_used.min(), vmax=pea_used.max())
    cmap = mpl.colormaps.get_cmap('viridis')

    F6, F7, F9 = fractions(cond, fit_p['locked_params']['gamma_fsk'])
    da_smooth = np.logspace(np.log10(real.min() / 3),
                            np.log10(real.max() * 3), 60)
    D_FSK = fit_p['free_params']['D_FSK']
    EPS6  = fit_p['free_params']['eps6']
    EPS7  = fit_p['free_params']['eps7']
    zero_idx = list(conc).index(0.0)

    for j_pos, j in enumerate(bin_keep):
        row = med[:, j]; msk = mask[:, j]
        good = msk & np.isfinite(row)
        if good.sum() < 3: continue
        y0 = row[zero_idx] if msk[zero_idx] and np.isfinite(row[zero_idx]) else np.nan
        if not np.isfinite(y0) or y0 <= 0: continue
        y_norm = row / y0
        ye_norm = sems[:, j] / y0 if sems is not None else None
        x = np.where(np.asarray(conc) > 0, np.asarray(conc, float), z)
        ok = np.isfinite(y_norm)
        if ok.sum() < 2: continue
        t = norm_color(pea[j])
        color = cmap(0.4 + 0.55 * t)
        if ye_norm is not None:
            ye_safe = np.where(np.isfinite(ye_norm), ye_norm, 0)
            ax.errorbar(x[ok], y_norm[ok], yerr=ye_safe[ok],
                        fmt='o', color=color, ms=2.0, mew=0,
                        capsize=0.8, lw=0.4, alpha=0.95, zorder=4)
        else:
            ax.plot(x[ok], y_norm[ok], 'o', color=color, ms=2.0,
                    mew=0, alpha=0.95, zorder=4)
        y_curve = np.array([predict_2eps(da, pea[j], F6, F7, F9,
                                         D_FSK, EPS6, EPS7)
                            for da in da_smooth])
        ax.plot(da_smooth, y_curve, '-', color=color,
                lw=fs.LINE_WIDTH, alpha=0.9, zorder=3)

    ax.set_title(f'{label}\n{sub}', color=fs.COLOR_GI,
                 fontsize=fs.FONT_SIZE, pad=2, linespacing=1.05)
    r2 = r2_per_cond.get(cond, {}).get('r2')
    if r2 is not None:
        col_r2 = '#0a6e0a' if r2 > 0.7 else ('#a06000' if r2 > 0 else '#a01010')
        ax.text(0.04, 0.95, f'R²={r2:+.2f}',
                transform=ax.transAxes, ha='left', va='top',
                fontsize=fs.FONT_SIZE - 1.5, color=col_r2,
                style='italic', fontweight='bold')

def main():
    plt.rcParams['figure.constrained_layout.use'] = False

    cache = np.load(DATA / 'panel_4b_drd2fsk.npz')
    with open(DATA / 'panel_d_gi_results_2eps.json') as f:
        fit_p = json.load(f)
    r2_per_cond = fit_p['fit_metrics']['per_cond']

    print(f'figsize: {FIGSIZE_W_CM:.2f} × {PANEL_C_FIGSIZE_H_CM:.1f} cm')
    print(f'per-subpanel width: {PANEL_C_SUBPANEL_W_CM:.2f} cm '
          f'(matches panel c)')

    fig = plt.figure(figsize=(fs.cm_to_inch(FIGSIZE_W_CM),
                              fs.cm_to_inch(PANEL_C_FIGSIZE_H_CM)))
    gs = fig.add_gridspec(1, N_PANELS, width_ratios=[1] * N_PANELS,
                          wspace=WSPACE, left=LM, right=RM,
                          top=TM, bottom=BM)
    axes = []
    for i in range(N_PANELS):
        if i == 0:
            ax = fig.add_subplot(gs[0, i])
        else:
            ax = fig.add_subplot(gs[0, i], sharey=axes[0])
        axes.append(ax)

    for ax, (cond, label, sub) in zip(axes, CONDS):
        plot_one(ax, cache, cond, label, sub, fit_p, r2_per_cond)

    axes[0].set_ylim(0, 1.15)
    axes[0].set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axes[0].set_ylabel('Normalized cAMP', labelpad=2, fontsize=fs.FONT_SIZE)
    for ax in axes[1:]:
        plt.setp(ax.get_yticklabels(), visible=False)
    for ax in axes:
        ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1,
                      fontsize=fs.FONT_SIZE - 0.5)

    fig.canvas.draw()
    tb = fig.get_tightbbox(fig.canvas.get_renderer())
    save_bbox = Bbox.from_extents(
        tb.x0 - LEFT_MARGIN_CM / 2.54,
        tb.y0,
        tb.x1 + 0.30 / 2.54,
        tb.y1,
    )
    out = PANEL / 'panel_4bD_drd2_WT_AC6only'
    fig.savefig(f'{out}.png', dpi=DPI_PNG, bbox_inches=save_bbox)
    fig.savefig(f'{out}.svg', bbox_inches=save_bbox)
    fig.savefig(f'{out}.pdf', bbox_inches=save_bbox)
    print(f'→ {out}.png/.svg/.pdf')
    print(f'Saved: {save_bbox.width*2.54:.2f} × {save_bbox.height*2.54:.2f} cm')

if __name__ == '__main__':
    main()
