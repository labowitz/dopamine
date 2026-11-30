#!/usr/bin/env python3
"""
Figure 2.6 — Panel c only.
DRD1 dose-response under double-AC siRNA combinations, with the
Phase D6 per-AC operational model **forward-predicting** the data
(no fit; per-AC parameters identified entirely from panel b's singles).

Three sub-panels: AC6+AC7 (ΔAC9) | AC6+AC9 (ΔAC7) | AC7+AC9 (ΔAC6)
Plus a viridis colorbar at right encoding PE-A (DRD1 surface expression).

Geometry: plot area = 3/5 × 15.5 cm = 9.3 cm wide (matches the column
pitch of panel b's 5-column layout); plus a 1 cm whitespace margin on
the LEFT of the figure file. Total file width = 10.3 cm; height = 5.0 cm.
Arial 7pt throughout.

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
from matplotlib.transforms import Bbox

HERE   = Path(__file__).resolve().parent
BUNDLE = HERE.parent  # panel_c_DRD1_doubles_predict/
DATA   = BUNDLE / 'data'
sys.path.insert(0, str(HERE))
import figure_style as fs
import d6_predict as D6

# ─── Layout constants ────────────────────────────────────────────────
# Reference canvas width (matches panel b's full canvas)
REF_CANVAS_WIDTH_CM = 15.5
# Panel c occupies 3/5 of the canvas (this 3/5 INCLUDES the colorbar +
# y-label + colorbar label decorations — i.e. the entire rendered footprint)
PLOT_WIDTH_CM       = REF_CANVAS_WIDTH_CM * 3 / 5            # = 9.3
LEFT_MARGIN_CM      = 1.0   # whitespace on the LEFT of the figure file
PANEL_WIDTH_CM      = PLOT_WIDTH_CM + LEFT_MARGIN_CM         # = 10.3
PANEL_HEIGHT_CM     = 5.0   # match panel b
DPI_PNG             = 600

# ─── Conditions and labels (the 3 doubles) ────────────────────────────
ROW_C = [
    ('AC6+AC7 (siAC9)', 'AC6+AC7', 'ΔAC9'),
    ('AC6+AC9 (siAC7)', 'AC6+AC9', 'ΔAC7'),
    ('AC7+AC9 (siAC6)', 'AC7+AC9', 'ΔAC6'),
]

# ─── Helpers (lifted from panel_bcd_unified.py) ───────────────────────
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
    """Reference WT vehicle line — pulled from the WT condition that
    coexists in the same .npz cache as the doubles."""
    if 'WT (siNT)__medians' not in cache.files:
        return None, None
    ext = get_drd1(cache, 'WT (siNT)')
    med, msk, conc = ext['medians'], ext['mask'], ext['conc']
    z = list(conc).index(0.0)
    for j in range(med.shape[1] - 1, -1, -1):
        if msk[z, j] and np.isfinite(med[z, j]):
            return float(med[z, j]), float(ext['pea_centres'][j])
    return None, None

def plot_drd1_panel(ax, cache, cond, title, sub, norm_color, cmap,
                    wt_baseline, P_d6, p_gs, contam_response, f_contam_drd1, r2):
    """One DRD1 sub-panel: dose-response curves + Phase D6 model overlay (predict)."""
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
    ax.text(0.04, 0.95, f'predict{r2_str}',
            transform=ax.transAxes, ha='left', va='top',
            fontsize=fs.FONT_SIZE - 1.5, color='#a83232',
            style='italic', fontweight='bold')

# ─── Main figure ─────────────────────────────────────────────────────
def main():
    fs.apply_style()

    # See panel b for why v3 is OFF here: drift correction recipe doesn't
    # translate from FSK to no-FSK conditions. Panels b/c stay on v2.
    USE_V3_CACHE = True   # canonical extraction from .npy (matches panel b)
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
    pred_metrics = d6_res.get('predict_metrics', {})

    with open(DATA / 'Fig2c_DRD1_params.json') as f:
        fig2c_d1 = json.load(f)
    def _v(p): return float(p['value']) if isinstance(p, dict) else float(p)
    p_gs = {k: _v(v) for k, v in fig2c_d1['baseline']['params'].items()
            if not k.startswith('cf_')}

    # PE-A normalization (use ALL doubles' bins so the colorbar is consistent
    # within this panel — same scale as panel b would use only if both share
    # the universal cache). For this panel we just span the doubles' bins.
    all_pea = []
    for cond, _, _ in ROW_C:
        ext = get_drd1(cache_drd1, cond)
        any_valid = ext['mask'].any(axis=0)
        all_pea.extend(ext['pea_centres'][any_valid])
    pea_min = max(min(all_pea), 100); pea_max = max(all_pea)
    norm_color = mcolors.LogNorm(vmin=pea_min, vmax=pea_max)
    cmap = mpl.colormaps.get_cmap('viridis')

    wt_baseline, _ = wt_baseline_at_top_bin(cache_drd1)

    # ─── Layout ───
    # 3 sub-panels in a single row, NO colorbar. The PE-A scale is shared
    # with panel b (identical viridis + LogNorm range [324.2, 2646.0]);
    # caption references panel b's colorbar.
    #
    # Geometry locked to panel b's per-sub-panel dimensions: same figsize
    # height (5.0 cm), same LM/RM/TM/BM, same wspace. We scale the figsize
    # width to 3/5 of panel b's so that 3 sub-panels here render at exactly
    # the same width and height as panel b's individual sub-panels.
    plt.rcParams['figure.constrained_layout.use'] = False
    PANEL_B_WIDTH_CM = 15.5
    PANEL_B_HEIGHT_CM = 5.0
    figsize_w_cm = PANEL_B_WIDTH_CM * 3 / 5   # = 9.3 cm
    figsize_h_cm = PANEL_B_HEIGHT_CM           # = 5.0 cm — SAME as panel b so the
                                               # axis area (TM-BM frac of figsize_h)
                                               # is identical. Saved file ends up
                                               # ~0.5 cm shorter than panel b because
                                               # panel b's colorbar extends its bbox.
    fig = plt.figure(figsize=(fs.cm_to_inch(figsize_w_cm),
                              fs.cm_to_inch(figsize_h_cm)))

    n_cols = 3
    LM, RM, TM, BM = 0.06, 0.94, 0.78, 0.22   # mirror panel b
    gs = fig.add_gridspec(
        nrows=1, ncols=n_cols,
        width_ratios=[1] * n_cols,
        wspace=0.18, left=LM, right=RM, top=TM, bottom=BM,
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(n_cols)]
    cbar_ax = None  # no colorbar — shared with panel b

    # Plot the 3 sub-panels
    for (cond, title, sub), ax in zip(ROW_C, axes):
        r2 = pred_metrics.get(cond, {}).get('r2')
        plot_drd1_panel(ax, cache_drd1, cond, title, sub,
                        norm_color, cmap, wt_baseline, P_d6, p_gs,
                        contam_response, f_contam_drd1, r2)
        ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)
    axes[0].set_ylabel('Normalized cAMP', labelpad=2, fontsize=fs.FONT_SIZE)
    for ax in axes[1:]:
        ax.set_yticklabels([])

    # No colorbar — PE-A scale is shared with panel b (identical viridis +
    # LogNorm). Caption should read: "Color scale as in (b)".

    # ─── Save with custom bbox: extend tight bbox by 1 cm on the left ───
    fig.canvas.draw()
    tb = fig.get_tightbbox(fig.canvas.get_renderer())
    left_pad_in = LEFT_MARGIN_CM / 2.54
    save_bbox = Bbox.from_extents(
        tb.x0 - left_pad_in,   # extend left edge
        tb.y0,
        tb.x1,
        tb.y1,
    )

    out = BUNDLE / 'panel_4c_doubles_predict'
    fig.savefig(f'{out}.png', dpi=DPI_PNG, bbox_inches=save_bbox)
    fig.savefig(f'{out}.svg', bbox_inches=save_bbox)
    fig.savefig(f'{out}.pdf', bbox_inches=save_bbox)
    saved_w_cm = save_bbox.width * 2.54
    saved_h_cm = save_bbox.height * 2.54
    print(f'→ {out}.png/.svg/.pdf')
    print(f'Saved file: {saved_w_cm:.2f} × {saved_h_cm:.2f} cm '
          f'(tight render {tb.width*2.54:.2f} cm + {LEFT_MARGIN_CM:.1f} cm left margin) '
          f'at {DPI_PNG} dpi')

if __name__ == '__main__':
    main()
