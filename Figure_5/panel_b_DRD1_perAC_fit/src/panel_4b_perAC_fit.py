#!/usr/bin/env python3
"""
Figure 2.6 — Panel b only.
DRD1 dose-response under per-AC isolation siRNA conditions, with Phase D6
per-AC operational model fits overlaid.

Five sub-panels: WT (siNT) | AC6 only (ΔAC7+9) | AC7 only (ΔAC6+9) |
                AC9 only (ΔAC6+7) | None / ΔTriple (ΔAC6+7+9)
Plus a viridis colorbar at right encoding PE-A (DRD1 surface expression).

Sized to 15.5 cm wide × 5.0 cm tall (matches the qPCR panel a width with
breathing-room margins; Arial 7 throughout).

Run from anywhere — paths resolved relative to this file's location.
"""
from __future__ import annotations
import sys, json
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.ticker as mticker
from matplotlib.cm import ScalarMappable

HERE   = Path(__file__).resolve().parent
BUNDLE = HERE.parent  # panel_b_DRD1_perAC_fit/
DATA   = BUNDLE / 'data'
sys.path.insert(0, str(HERE))
import figure_style as fs
import d6_predict as D6

# ─── Layout constants ────────────────────────────────────────────────
# Figure is sized smaller than the panel-a/full-canvas width so the AC
# pathway schematic can sit beside it on the thesis canvas. The schematic
# is placed in Affinity Designer at composition time; the figure file
# itself is just the 5 sub-panels + inset colorbar, no built-in gutter.
PANEL_WIDTH_CM  = 13.0
PANEL_HEIGHT_CM = 5.0
DPI_PNG         = 600

# ─── Conditions and labels ────────────────────────────────────────────
ROW_B = [
    ('WT (siNT)',             'WT',           'no siRNA'),
    ('AC6 only (siAC7+9)',    'AC6 only',     'ΔAC7 + ΔAC9'),
    ('AC7 only (siAC6+9)',    'AC7 only',     'ΔAC6 + ΔAC9'),
    ('AC9 only (siAC6+7)',    'AC9 only',     'ΔAC6 + ΔAC7'),
    ('Triple KD (siAC6+7+9)', 'None',         'ΔAC6 + AC7 + AC9'),
]

# ─── Helpers (lifted verbatim from panel_bcd_unified.py) ──────────────
def get_drd1(cache, cond):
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

def wt_baseline_at_top_bin(cache):
    ext = get_drd1(cache, 'WT (siNT)')
    med, msk, conc = ext['medians'], ext['mask'], ext['conc']
    z = list(conc).index(0.0)
    for j in range(med.shape[1] - 1, -1, -1):
        if msk[z, j] and np.isfinite(med[z, j]):
            return float(med[z, j]), float(ext['pea_centres'][j])
    return None, None

def plot_drd1_panel(ax, cache, cond, title, sub, norm_color, cmap,
                    wt_baseline, P_d6, p_gs, contam_response, f_contam_drd1, r2):
    """One DRD1 sub-panel: dose-response curves + Phase D6 model overlay."""
    ext = get_drd1(cache, cond)
    medians = ext['medians']; sems = ext['sems']; mask = ext['mask']
    pea = ext['pea_centres']; conc = ext['conc']
    n_pe = medians.shape[1]
    z, real = fmt_dose(ax, conc)
    bg = tuple(0.08 * c + 0.92 for c in mpl.colors.to_rgb(fs.COLOR_GS))
    ax.set_facecolor(bg)
    if wt_baseline is not None:
        ax.axhline(wt_baseline, color='#666', lw=0.6, ls='--',
                   alpha=0.85, zorder=2)

    F6, F7, F9, _ = D6.fractions_qpcr(cond, P_d6.get('gamma', 1.0))
    da_fine = np.logspace(np.log10(real.min()) - 0.5,
                          np.log10(real.max()) + 0.3, 120)
    for j in range(n_pe):
        col_mask = mask[:, j]
        if col_mask.sum() < 2: continue
        y = medians[:, j].copy(); ye = sems[:, j].copy()
        y[~col_mask] = np.nan
        x = np.where(np.asarray(conc) > 0, np.asarray(conc, float), z)
        good = np.isfinite(y)
        if good.sum() < 2: continue
        color = cmap(norm_color(pea[j]))
        tau = float(pea[j]); fc = float(f_contam_drd1[j])
        y_curve = np.array(
            [(1 - fc) * D6.predict_drd1_d6(da, tau, F6, F7, F9, P_d6, p_gs)
             + fc * contam_response for da in da_fine])
        y0 = D6.predict_drd1_d6(0.0, tau, F6, F7, F9, P_d6, p_gs)
        y_zero = (1 - fc) * y0 + fc * contam_response
        x_full = np.concatenate([[z], da_fine])
        y_full = np.concatenate([[y_zero], y_curve])
        ax.plot(x_full, y_full, '-', color=color, lw=fs.LINE_WIDTH,
                alpha=0.85, zorder=3)
        ye_safe = np.where(np.isfinite(ye), ye, 0)
        ax.errorbar(x[good], y[good], yerr=ye_safe[good],
                    fmt='o', color=color, ms=2.0, mew=0,
                    capsize=0.8, lw=0.4, alpha=0.95, zorder=4)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title(f'{title}\n({sub})', color=fs.COLOR_GS,
                 fontsize=fs.FONT_SIZE, pad=2, linespacing=1.05)
    r2_str = f' R²={r2:.2f}' if r2 is not None else ''
    ax.text(0.04, 0.95, f'fit{r2_str}',
            transform=ax.transAxes, ha='left', va='top',
            fontsize=fs.FONT_SIZE - 1.5, color='#2c5e2e',
            style='italic', fontweight='bold')

# ─── Main figure ─────────────────────────────────────────────────────
def main():
    fs.apply_style()

    # NB: USE_V3_CACHE is FALSE here. The Fig 2_4 per-row drift correction
    # was designed for FSK conditions (low-PE-A anchor = FSK plateau, lift
    # to ceiling). Applied to DRD1 panels (no FSK), the low-PE-A anchor is
    # basal cAMP plus DRD1+ contamination; "lifting" it incorrectly absorbs
    # biological signal into a drift term and distorts the dose-response.
    # Panel d uses v3 (FSK present, recipe applies). Panels b/c stay on v2.
    USE_V3_CACHE = True   # CANONICAL recipe (no FSK drift, no contamination,
                          # standard reporter-floor + FSK ceiling). Reproduces
                          # v2 cache within 1-5% in y_norm.
    if USE_V3_CACHE and (DATA / 'panel_4b_drd1_v3.npz').exists():
        cache_drd1 = np.load(DATA / 'panel_4b_drd1_v3.npz', allow_pickle=False)
        print('Loaded v3 DRD1 cache')
    else:
        cache_drd1 = np.load(DATA / 'panel_4b_drd1.npz', allow_pickle=False)
        print('Loaded v2 DRD1 cache (legacy)')
    with open(DATA / 'panel_4b_meta.json') as f:
        meta = json.load(f)
    f_contam_drd1 = np.asarray(meta['f_contam_drd1'])

    with open(DATA / 'phase_d6_results.json') as f:
        d6_res = json.load(f)
    P_d6 = d6_res['params']
    contam_response = d6_res['CONTAM_RESPONSE']
    iso_metrics = d6_res.get('isolation_metrics', {})

    with open(DATA / 'Fig2c_DRD1_params.json') as f:
        fig2c_d1 = json.load(f)
    def _v(p): return float(p['value']) if isinstance(p, dict) else float(p)
    p_gs = {k: _v(v) for k, v in fig2c_d1['baseline']['params'].items()
            if not k.startswith('cf_')}

    # PE-A normalization for viridis
    all_pea = []
    for cond, _, _ in ROW_B:
        ext = get_drd1(cache_drd1, cond)
        any_valid = ext['mask'].any(axis=0)
        all_pea.extend(ext['pea_centres'][any_valid])
    pea_min = max(min(all_pea), 100); pea_max = max(all_pea)
    norm_color = mcolors.LogNorm(vmin=pea_min, vmax=pea_max)
    cmap = mpl.colormaps.get_cmap('viridis')

    wt_baseline, _ = wt_baseline_at_top_bin(cache_drd1)

    # ─── Layout ───
    # 5 sub-panels in a row. The PE-A colorbar is an INSET inside the
    # rightmost ("None / ΔTriple") sub-panel; its long-form label sits
    # vertically along the right edge of the figure, outside the axes.
    plt.rcParams['figure.constrained_layout.use'] = False
    fig = plt.figure(figsize=(fs.cm_to_inch(PANEL_WIDTH_CM),
                              fs.cm_to_inch(PANEL_HEIGHT_CM)))

    n_cols = 5
    LM, RM, TM, BM = 0.06, 0.94, 0.78, 0.22   # leave 6% on the right for the
                                              # vertical 'PE-A …' label
    gs = fig.add_gridspec(
        nrows=1, ncols=n_cols,
        width_ratios=[1] * n_cols,
        wspace=0.18, left=LM, right=RM, top=TM, bottom=BM,
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(n_cols)]

    # Plot the 5 sub-panels
    for (cond, title, sub), ax in zip(ROW_B, axes):
        r2 = iso_metrics.get(cond, {}).get('r2')
        plot_drd1_panel(ax, cache_drd1, cond, title, sub,
                        norm_color, cmap, wt_baseline, P_d6, p_gs,
                        contam_response, f_contam_drd1, r2)
        ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)
    axes[0].set_ylabel('Normalized cAMP', labelpad=2, fontsize=fs.FONT_SIZE)
    for ax in axes[1:]:
        ax.set_yticklabels([])

    # ─── Viridis colorbar (PE-A) — inside the rightmost sub-panel ───
    # Use fig.add_axes (in figure-fraction coords) instead of inset_axes
    # so the colorbar renders correctly in SVG (inset_axes can leak white
    # in some matplotlib + SVG-renderer combinations).
    last_ax = axes[-1]
    last_pos = last_ax.get_position()   # in figure fractions
    # Thin vertical strip in the upper portion of the last axes, with
    # tick labels on the LEFT and the colorbar label hugging the RIGHT.
    cb_w  = 0.020
    cb_h  = 0.34
    cb_x0 = last_pos.x1 - cb_w - 0.015
    cb_y0 = last_pos.y0 + 0.40 * (last_pos.y1 - last_pos.y0)
    cbar_ax = fig.add_axes([cb_x0, cb_y0, cb_w, cb_h])

    sm = ScalarMappable(cmap=cmap, norm=norm_color); sm.set_array([])
    cbar = fig.colorbar(sm, cax=cbar_ax)
    used = [t for t in [700, 2500] if pea_min <= t <= pea_max]
    if len(used) < 2:
        used = [int(round(pea_min)), int(round(pea_max))]
    cbar.ax.yaxis.set_major_locator(mticker.FixedLocator(used))
    cbar.ax.yaxis.set_major_formatter(mticker.FuncFormatter(
        lambda v, _: f'{int(round(v))}'))
    cbar.ax.minorticks_off()
    cbar.ax.tick_params(labelsize=fs.FONT_SIZE - 2, length=1.5,
                        labelleft=True, labelright=False,
                        left=True, right=False)
    cbar.ax.yaxis.set_ticks_position('left')
    # Make sure the bar swatch is filled in SVG output (matplotlib's default
    # vector colorbar can render as empty in some viewers).
    for collection in cbar_ax.collections:
        collection.set_rasterized(True)

    # Colorbar label — short two-line variant that fits inside the panel
    # without overflowing into the title. rotation=90 = reads bottom-up.
    cbar.set_label(
        'PE-A (a.u.)\nDRD1 expression',
        rotation=90,
        fontsize=fs.FONT_SIZE - 1,
        labelpad=2,
    )
    # Place the label on the right side of the colorbar (axis right) so
    # it's flush with the bar.
    cbar.ax.yaxis.set_label_position('right')

    out = BUNDLE / 'panel_4b_perAC_fit'
    fig.savefig(f'{out}.png', dpi=DPI_PNG, bbox_inches='tight')
    fig.savefig(f'{out}.svg', bbox_inches='tight')
    fig.savefig(f'{out}.pdf', bbox_inches='tight')
    print(f'→ {out}.png/.svg/.pdf')
    print(f'Figure size: {PANEL_WIDTH_CM} × {PANEL_HEIGHT_CM} cm at {DPI_PNG} dpi')

if __name__ == '__main__':
    main()
