#!/usr/bin/env python3
"""
Unified Figure 2.6 — panels b, c, d in one canvas (17.4 cm × 13 cm).

Top row (b): 5 DRD1+siAC fits — WT, AC6 only, AC7 only, AC9 only, None (Triple).
Bottom row (c + d): 3 DRD1 predictions (doubles) + 2 DRD2+FSK panels.
All 5 bottom panels share the same column width as the top row's 5 panels.

Models:
- Top + DRD1 doubles use Phase D6 (per-AC operational, locked sensor).
- DRD2 right panel uses per-(condition, PE-A bin) ε-only fit
  with Kd_DRD2, n_R locked from Fig 2c (DRD2 baseline operational fit).

Run after extract_data.py + extract_drd2_raw.py + Phase D6 fit.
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
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent  # panel_BC_DRD1_doseresponse/
DATA = BUNDLE / 'data'
sys.path.insert(0, str(HERE))
import figure_style as fs
import d6_predict as D6

# ──────────────────────────────────────────────────────────────────
# Layout: 5 panels per row, both rows share width
# ──────────────────────────────────────────────────────────────────
ROW_B = [
    ('WT (siNT)',             'WT',           'no siRNA'),
    ('AC6 only (siAC7+9)',    'AC6 only',     'ΔAC7 + ΔAC9'),
    ('AC7 only (siAC6+9)',    'AC7 only',     'ΔAC6 + ΔAC9'),
    ('AC9 only (siAC6+7)',    'AC9 only',     'ΔAC6 + ΔAC7'),
    ('Triple KD (siAC6+7+9)', 'None',         'ΔAC6 + AC7 + AC9'),
]
ROW_CD_DRD1 = [
    ('AC6+AC7 (siAC9)',       'AC6+AC7',      'ΔAC9'),
    ('AC6+AC9 (siAC7)',       'AC6+AC9',      'ΔAC7'),
    ('AC7+AC9 (siAC6)',       'AC7+AC9',      'ΔAC6'),
]
PEA_MIN_OVERLAY = 400.0

LEFT_DRD2_CONDS = [
    'WT (siNT)',
    'AC9 only (siAC6+7)',
    'AC7+AC9 (siAC6)',
    'Triple KD (siAC6+7+9)',
]
LEFT_DRD2_LABELS = {
    'WT (siNT)':              'WT',
    'AC9 only (siAC6+7)':     'AC9 only',
    'AC7+AC9 (siAC6)':        'AC7+AC9',
    'Triple KD (siAC6+7+9)':  'ΔTriple',
}
LEFT_DRD2_COLORS = {
    'WT (siNT)':              '#E8792B',
    'AC9 only (siAC6+7)':     '#7570b3',
    'AC7+AC9 (siAC6)':        '#1f77b4',
    'Triple KD (siAC6+7+9)':  '#000000',
}
RIGHT_DRD2_PAIR = [
    ('WT (siNT)',       'WT',           'Oranges'),
    ('AC6+AC9 (siAC7)', 'ΔAC7 (siAC7)', 'Blues'),
]

# ──────────────────────────────────────────────────────────────────
# Helpers shared with original BC notebook
# ──────────────────────────────────────────────────────────────────
def get_drd1(cache, cond):
    return {
        'medians':     cache[f'{cond}__medians'],
        'sems':        cache[f'{cond}__sems'],
        'mask':        cache[f'{cond}__mask'],
        'pea_centres': cache[f'{cond}__pea_centres'],
        'conc':        cache[f'{cond}__conc'],
    }

def get_drd2_norm(cache, cond):
    return {
        'medians':     cache[f'{cond}__medians'],
        'sems':        cache[f'{cond}__sems'],
        'mask':        cache[f'{cond}__mask'],
        'pea_centres': cache[f'{cond}__pea_centres'],
        'conc':        cache[f'{cond}__conc'],
    }

def get_drd2_raw(cache, cond):
    return {
        'raw_medians': cache[f'{cond}__raw_medians'],
        'raw_sems':    cache[f'{cond}__raw_sems'],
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

# ──────────────────────────────────────────────────────────────────
# DRD1 panel plotter (Phase D6 model overlay)
# ──────────────────────────────────────────────────────────────────
def plot_drd1_panel(ax, cache, cond, title, sub, norm_color, cmap,
                    wt_baseline, P_d6, p_gs, contam_response, f_contam_drd1,
                    status, r2):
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
        y_curve = np.array([(1 - fc) * D6.predict_drd1_d6(da, tau, F6, F7, F9, P_d6, p_gs)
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
    if status == 'fit':
        tag, tag_color = 'fit', '#2c5e2e'
    else:
        tag, tag_color = 'predict', '#a83232'
    r2_str = f' R²={r2:.2f}' if r2 is not None else ''
    ax.text(0.04, 0.95, f'{tag}{r2_str}',
            transform=ax.transAxes, ha='left', va='top',
            fontsize=fs.FONT_SIZE - 1.5, color=tag_color,
            style='italic', fontweight='bold')

# ──────────────────────────────────────────────────────────────────
# DRD2 left panel — RAW Cit/KO ratios across conditions
# ──────────────────────────────────────────────────────────────────
def per_dose_mean_raw(ext):
    med = ext['raw_medians']; sem = ext['raw_sems']; pea = ext['pea_centres']
    bin_keep = pea >= PEA_MIN_OVERLAY
    ys, es = [], []
    for ci in range(med.shape[0]):
        row_med = med[ci, bin_keep]; row_sem = sem[ci, bin_keep]
        good = np.isfinite(row_med)
        if good.sum() == 0:
            ys.append(np.nan); es.append(np.nan)
        else:
            ys.append(np.nanmean(row_med[good]))
            es.append(np.nanmean(row_sem[good])
                      if np.isfinite(row_sem[good]).any() else np.nan)
    return np.array(ys), np.array(es)

def plot_drd2_left(ax, cache_raw, REPORTER_BG):
    bg = tuple(0.08 * c + 0.92 for c in mpl.colors.to_rgb(fs.COLOR_GI))
    ax.set_facecolor(bg)
    ext0 = get_drd2_raw(cache_raw, LEFT_DRD2_CONDS[0])
    z, _real = fmt_dose(ax, ext0['conc'])
    ax.axhline(REPORTER_BG, color='#888', lw=0.5, ls=':', alpha=0.7, zorder=1)
    for cond in LEFT_DRD2_CONDS:
        ext = get_drd2_raw(cache_raw, cond)
        ys, es = per_dose_mean_raw(ext)
        x = np.where(np.asarray(ext['conc']) > 0,
                     np.asarray(ext['conc'], float), z)
        ok = np.isfinite(ys)
        if ok.sum() < 2: continue
        is_wt = (cond == 'WT (siNT)')
        ax.errorbar(x[ok], ys[ok],
                    yerr=np.where(np.isfinite(es[ok]), es[ok], 0),
                    fmt='-o', color=LEFT_DRD2_COLORS[cond],
                    ms=2.2, lw=fs.LINE_WIDTH * (1.4 if is_wt else 1.0),
                    capsize=0.8, mew=0, alpha=0.95,
                    label=LEFT_DRD2_LABELS[cond], zorder=4 if is_wt else 3)
    ax.set_ylim(0, 18)
    ax.set_yticks([0, 5, 10, 15])
    ax.set_title('AC6-KD’d → FSK\nresponse collapses',
                 color=fs.COLOR_GI, fontsize=fs.FONT_SIZE, pad=2, linespacing=1.05)
    ax.set_ylabel('Cit/KO ratio (raw)', labelpad=2, fontsize=fs.FONT_SIZE - 0.5)
    ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)
    ax.legend(loc='upper right', fontsize=fs.FONT_SIZE - 2,
              handlelength=1.0, handletextpad=0.3, borderaxespad=0.3,
              labelspacing=0.2, ncol=1)

# ──────────────────────────────────────────────────────────────────
# DRD2 right panel — per-bin ε fit, WT vs ΔAC7
# ──────────────────────────────────────────────────────────────────
def fit_per_bin_eps(ext, conc, p_gi, zero_idx):
    """Per-PE-A bin fit of y_norm(DA) = 1 − ε · ρ_DRD2(DA), with Kd, n locked.

    Returns dict[bin_j] → (eps, y_norm_data_array, y_pred_curve_func)
    """
    med = ext['medians']; sem = ext['sems']; mask = ext['mask']
    Kd = p_gi['Kd']; n_R = p_gi['n']; rho0 = p_gi.get('rho0', 0.0)
    DA_arr = np.asarray(conc, dtype=float)

    def rho_drd2(DA):
        DA = np.asarray(DA, dtype=float)
        DA_n = np.power(np.maximum(DA, 0), n_R)
        Kd_n = Kd ** n_R
        occ = np.where(DA > 0, DA_n / (DA_n + Kd_n), 0.0)
        return rho0 + (1 - rho0) * occ

    out = {}
    for j in range(med.shape[1]):
        row = med[:, j]; row_msk = mask[:, j]
        good = row_msk & np.isfinite(row)
        if good.sum() < 4: continue
        y0 = row[zero_idx] if row_msk[zero_idx] and np.isfinite(row[zero_idx]) else np.nan
        if not np.isfinite(y0) or y0 <= 0: continue
        y_norm = row / y0
        ye_norm = sem[:, j] / y0  # propagate SEM through normalization
        rho_d = rho_drd2(DA_arr[good])
        y_d = y_norm[good]
        # Fit: y_d = 1 − eps · rho
        # Least squares on eps in [0, 1]
        def resid(p): return (1 - p[0] * rho_d) - y_d
        try:
            r = least_squares(resid, [0.5], bounds=([0.0], [1.0]))
            eps = float(r.x[0])
        except Exception:
            continue
        out[j] = {'eps': eps, 'y_norm': y_norm, 'ye_norm': ye_norm,
                  'mask': row_msk, 'rho_drd2': rho_drd2}
    return out

def plot_drd2_right(ax, cache_norm, cbar_ax_extra=None):
    """Right DRD2 panel — per-PE-A bin WT (warm) vs ΔAC7 (cool), with model fits.
    Colorbars are placed in `cbar_ax_extra` (a 2-axis tuple: (cax_wt, cax_si))
    if provided, OUTSIDE the panel; otherwise inset compactly inside.
    """
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes
    bg = tuple(0.08 * c + 0.92 for c in mpl.colors.to_rgb(fs.COLOR_GI))
    ax.set_facecolor(bg)
    ext0 = get_drd2_norm(cache_norm, RIGHT_DRD2_PAIR[0][0])
    z, real = fmt_dose(ax, ext0['conc'])

    # Lock DRD2 receptor binding from Fig 2c
    with open(DATA / 'Fig2c_DRD2_params.json') as f:
        fig2c_d2 = json.load(f)
    def _v(p): return float(p['value']) if isinstance(p, dict) else float(p)
    p_gi = {k: _v(v) for k, v in fig2c_d2['baseline']['params'].items()
            if not k.startswith('cf_')}

    pea_centres = np.asarray(ext0['pea_centres'])
    bin_keep_idx = np.where(pea_centres >= PEA_MIN_OVERLAY)[0]
    pea_for_color = pea_centres[bin_keep_idx]
    norm_color = mcolors.LogNorm(vmin=pea_for_color.min(),
                                 vmax=pea_for_color.max())

    ax.axhline(1.0, color='#666', lw=0.6, ls='--', alpha=0.85, zorder=2)

    da_fine = np.logspace(np.log10(real.min()) - 0.5,
                          np.log10(real.max()) + 0.3, 120)
    conc = ext0['conc']
    zero_idx = list(conc).index(0.0)

    for cond, label, cmap_name in RIGHT_DRD2_PAIR:
        cmap = mpl.colormaps.get_cmap(cmap_name)
        ext = get_drd2_norm(cache_norm, cond)
        fits = fit_per_bin_eps(ext, conc, p_gi, zero_idx)
        for j in bin_keep_idx:
            if j not in fits: continue
            f = fits[j]
            t = norm_color(pea_centres[j])
            color = cmap(0.4 + 0.55 * t)
            rho = f['rho_drd2']
            y_curve = 1 - f['eps'] * rho(da_fine)
            y_zero = 1 - f['eps'] * rho(0.0)
            x_full = np.concatenate([[z], da_fine])
            y_full = np.concatenate([[y_zero], y_curve])
            ax.plot(x_full, y_full, '-', color=color, lw=fs.LINE_WIDTH,
                    alpha=0.9, zorder=3)
            x = np.where(np.asarray(conc) > 0, np.asarray(conc, float), z)
            ok = f['mask'] & np.isfinite(f['y_norm'])
            if ok.sum() < 2: continue
            ye_safe = np.where(np.isfinite(f['ye_norm'][ok]), f['ye_norm'][ok], 0)
            ax.errorbar(x[ok], f['y_norm'][ok], yerr=ye_safe,
                        fmt='o', color=color, ms=2.0, mew=0,
                        capsize=0.8, lw=0.4, alpha=0.95, zorder=4)

    ax.set_ylim(0, 1.15)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title('ΔAC7 deepens DRD2\ninhibition (loss of Gβγ)',
                 color=fs.COLOR_GI, fontsize=fs.FONT_SIZE, pad=2, linespacing=1.05)
    ax.set_ylabel('cAMP / cAMP(0 DA)', labelpad=2, fontsize=fs.FONT_SIZE - 0.5)
    ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)

    # Place colorbars in the dedicated external axes, side by side
    if cbar_ax_extra is not None:
        cax_wt, cax_si = cbar_ax_extra
        sm_wt = ScalarMappable(cmap=mpl.colormaps.get_cmap('Oranges'),
                               norm=norm_color); sm_wt.set_array([])
        sm_si = ScalarMappable(cmap=mpl.colormaps.get_cmap('Blues'),
                               norm=norm_color); sm_si.set_array([])
        cb_wt = plt.colorbar(sm_wt, cax=cax_wt)
        cb_si = plt.colorbar(sm_si, cax=cax_si)
        used = [t for t in [600, 2000, 8000]
                if pea_for_color.min() <= t <= pea_for_color.max()]
        if not used:
            used = [int(round(pea_for_color.min())), int(round(pea_for_color.max()))]
        cb_wt.ax.yaxis.set_major_locator(mticker.FixedLocator(used))
        cb_wt.ax.set_yticklabels([])
        cb_wt.ax.minorticks_off(); cb_wt.ax.tick_params(length=0)
        cb_si.ax.yaxis.set_major_locator(mticker.FixedLocator(used))
        cb_si.ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f'{int(v)}'))
        cb_si.ax.minorticks_off()
        cb_si.ax.tick_params(labelsize=fs.FONT_SIZE - 2, length=1.5)

        # Use ax.text() inside the right DRD2 panel (guaranteed visible);
        # figure-text outside the gutter axes can get clipped by tight bbox.
        ax.text(0.04, 0.95, 'WT', transform=ax.transAxes, ha='left', va='top',
                fontsize=fs.FONT_SIZE - 1.5, color='#bb5210', fontweight='bold')
        ax.text(0.04, 0.83, 'ΔAC7', transform=ax.transAxes, ha='left', va='top',
                fontsize=fs.FONT_SIZE - 1.5, color='#1f4f7f', fontweight='bold')
        # PE-A label below the swatches (between them) — use figure coords
        fig = cax_wt.figure
        pos_wt = cax_wt.get_position()
        pos_si = cax_si.get_position()
        fig.text((pos_wt.x0 + pos_si.x1) / 2, pos_wt.y0 - 0.012, 'PE-A',
                 ha='center', va='top',
                 fontsize=fs.FONT_SIZE - 2, color='#444', style='italic')

# ──────────────────────────────────────────────────────────────────
# Main figure
# ──────────────────────────────────────────────────────────────────
def main():
    fs.apply_style()

    cache_drd1 = np.load(DATA / 'panel_4b_drd1.npz', allow_pickle=False)
    cache_drd2_norm = np.load(DATA / 'panel_4b_drd2fsk.npz', allow_pickle=False)
    cache_drd2_raw  = np.load(DATA / 'panel_4b_drd2fsk_raw.npz', allow_pickle=False)
    with open(DATA / 'panel_4b_meta.json') as f:
        meta = json.load(f)
    REPORTER_BG = float(meta['REPORTER_BG'])
    f_contam_drd1 = np.asarray(meta['f_contam_drd1'])

    with open(DATA / 'phase_d6_results.json') as f:
        d6_res = json.load(f)
    P_d6 = d6_res['params']
    contam_response = d6_res['CONTAM_RESPONSE']

    with open(DATA / 'Fig2c_DRD1_params.json') as f:
        fig2c_d1 = json.load(f)
    def _v(p): return float(p['value']) if isinstance(p, dict) else float(p)
    p_gs = {k: _v(v) for k, v in fig2c_d1['baseline']['params'].items()
            if not k.startswith('cf_')}

    iso_metrics = d6_res.get('isolation_metrics', {})
    pred_metrics = d6_res.get('predict_metrics', {})

    # PE-A normalization for viridis (DRD1 panels)
    all_pea = []
    for cond, _, _ in ROW_B + ROW_CD_DRD1:
        ext = get_drd1(cache_drd1, cond)
        any_valid = ext['mask'].any(axis=0)
        all_pea.extend(ext['pea_centres'][any_valid])
    pea_min = max(min(all_pea), 100); pea_max = max(all_pea)
    norm_color = mcolors.LogNorm(vmin=pea_min, vmax=pea_max)
    cmap = mpl.colormaps.get_cmap('viridis')

    wt_baseline, _ = wt_baseline_at_top_bin(cache_drd1)

    # ─── Figure layout ───
    plt.rcParams['figure.constrained_layout.use'] = False
    W_CM, H_CM = 17.4, 12.5
    fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))

    LM, RM = 0.05, 0.94
    n_cols = 5

    # Top row (b): 5 DRD1 fits + colorbar
    gs_b = fig.add_gridspec(
        nrows=1, ncols=n_cols + 1,
        width_ratios=[1] * n_cols + [0.07],
        wspace=0.18, left=LM, right=RM, top=0.84, bottom=0.58,
    )
    axes_b = [fig.add_subplot(gs_b[0, i]) for i in range(n_cols)]
    cbar_ax_b = fig.add_subplot(gs_b[0, n_cols])

    # Bottom row (c + d): 3 DRD1 doubles + 2 DRD2 panels + colorbar gutter
    # for DRD2 right panel's two warm/cool colorbars.
    gs_cd = fig.add_gridspec(
        nrows=1, ncols=n_cols + 1,
        width_ratios=[1] * n_cols + [0.10],
        wspace=0.32,
        left=LM, right=RM, top=0.36, bottom=0.10,
    )
    axes_c = [fig.add_subplot(gs_cd[0, i]) for i in range(3)]
    ax_d_left = fig.add_subplot(gs_cd[0, 3])
    ax_d_right = fig.add_subplot(gs_cd[0, 4])

    # Two side-by-side thin axes for warm/cool swatches in the gutter
    cbar_pos = gs_cd[0, n_cols].get_position(fig)
    cb_w = (cbar_pos.x1 - cbar_pos.x0) / 2.5
    cb_h = (cbar_pos.y1 - cbar_pos.y0) * 0.45     # shorter — leaves room for top/bottom labels
    cb_x0 = cbar_pos.x0 + 0.005
    cb_y0 = cbar_pos.y0 + (cbar_pos.y1 - cbar_pos.y0 - cb_h) / 2 - 0.01
    cax_wt = fig.add_axes([cb_x0,             cb_y0, cb_w, cb_h])
    cax_si = fig.add_axes([cb_x0 + cb_w + 0.006, cb_y0, cb_w, cb_h])

    # Plot top row b
    for (cond, title, sub), ax in zip(ROW_B, axes_b):
        r2 = iso_metrics.get(cond, {}).get('r2')
        plot_drd1_panel(ax, cache_drd1, cond, title, sub,
                        norm_color, cmap, wt_baseline, P_d6, p_gs,
                        contam_response, f_contam_drd1,
                        status='fit', r2=r2)
        ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)
    axes_b[0].set_ylabel('Normalized cAMP', labelpad=2)
    for ax in axes_b[1:]:
        ax.set_yticklabels([])

    # Top-row colorbar
    sm = ScalarMappable(cmap=cmap, norm=norm_color); sm.set_array([])
    cbar = fig.colorbar(sm, cax=cbar_ax_b)
    cbar.set_label('PE-A (DRD1)', fontsize=fs.FONT_SIZE - 0.5, labelpad=2)
    used = [t for t in [700, 1500, 2500] if pea_min <= t <= pea_max]
    if len(used) < 2:
        used = [int(round(pea_min)), int(round(pea_max))]
    cbar.ax.yaxis.set_major_locator(mticker.FixedLocator(used))
    cbar.ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f'{int(round(v))}'))
    cbar.ax.minorticks_off()
    cbar.ax.tick_params(labelsize=fs.FONT_SIZE - 1, length=2.0)

    # Plot bottom row c (DRD1 doubles)
    for (cond, title, sub), ax in zip(ROW_CD_DRD1, axes_c):
        r2 = pred_metrics.get(cond, {}).get('r2')
        plot_drd1_panel(ax, cache_drd1, cond, title, sub,
                        norm_color, cmap, wt_baseline, P_d6, p_gs,
                        contam_response, f_contam_drd1,
                        status='predict', r2=r2)
        ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)
    axes_c[0].set_ylabel('Normalized cAMP', labelpad=2)
    for ax in axes_c[1:]:
        ax.set_yticklabels([])

    # Plot bottom row d (DRD2)
    plot_drd2_left(ax_d_left, cache_drd2_raw, REPORTER_BG)
    plot_drd2_right(ax_d_right, cache_drd2_norm,
                    cbar_ax_extra=(cax_wt, cax_si))

    # Row labels
    fig.text(0.005, 0.99, 'b', fontsize=fs.FONT_SIZE + 2, fontweight='bold', va='top')
    fig.text((LM + RM) / 2.0, 0.99,
             'DRD1 · per-AC isolations + WT + Triple → fit',
             ha='center', va='top', fontsize=fs.FONT_SIZE, color=fs.COLOR_GS)
    # Row c label (over the 3 DRD1 doubles)
    # Row d label (over the 2 DRD2 panels)
    fig.text(0.005, 0.46, 'c', fontsize=fs.FONT_SIZE + 2, fontweight='bold', va='top')
    fig.text(0.005 + 0.36, 0.46, 'DRD1 · double-AC predictions (cold)',
             ha='left', va='top', fontsize=fs.FONT_SIZE, color=fs.COLOR_GS)
    fig.text(0.005 + 0.62, 0.46, 'd',
             fontsize=fs.FONT_SIZE + 2, fontweight='bold', va='top')
    fig.text(0.005 + 0.66, 0.46, 'DRD2 + 10 µM forskolin · siAC',
             ha='left', va='top', fontsize=fs.FONT_SIZE, color=fs.COLOR_GI)

    out = BUNDLE / 'panel_bcd_unified'
    fig.savefig(f'{out}.png', dpi=300, bbox_inches='tight')
    fig.savefig(f'{out}.svg', bbox_inches='tight')
    fig.savefig(f'{out}.pdf', bbox_inches='tight')
    print(f'→ {out}.png/.svg/.pdf')
    print(f'Figure size: {W_CM} × {H_CM} cm')

if __name__ == '__main__':
    main()
