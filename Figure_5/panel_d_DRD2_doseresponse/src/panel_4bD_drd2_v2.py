#!/usr/bin/env python3
"""
DRD2 + 10 µM forskolin panel — v2.

Left: UNNORMALIZED (raw Cit/KO ratio) overlay of AC6-KD'd conditions vs WT.
      Shows the extent of forskolin-induction loss when AC6 is removed —
      the FSK plateau collapses from ~19 (WT) to ~3 (AC6-KD'd).
Right: WT vs ΔAC7 (siAC7 = AC6+AC9 only) shown per-PE-A bin with WARM/COOL
       colormap split: WT in oranges (warm), siAC7 in blues (cool).
       Each curve normalized to its own DA=0 plateau so the depth of inhibition
       is directly comparable.

Run after extract_data.py.
"""
from __future__ import annotations
import sys
import json
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.ticker as mticker
from matplotlib.cm import ScalarMappable

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
sys.path.insert(0, str(HERE))   # local figure_style.py
import figure_style as fs  # noqa

EXTRACT = BUNDLE / 'data'       # data/ in bundle root
FIG_OUT = BUNDLE                # outputs go to bundle root

# --- Right-panel overlay mode -------------------------------------------------
# 'two_eps'         -> 2-ε mechanistic fit (ε_6, ε_7 free; ε_9 = 0 locked because
#                      AC9 contribution F_9·V_max,9 ≈ 1.7% of AC6 — phantom param).
#                      γ_FSK locked at panel-b's γ_Gs. β = 0. 3 free params total.
#                      Reads panel_d_gi_results_2eps.json. Most defensible
#                      mechanistic statement: AC6 + AC7 Gi-inhibited, AC9 dropped
#                      on identifiability grounds.
# 'ac6_only'        -> AC6-only Gi (ε_7 = ε_9 = 0). 2 free params (ε_6, γ_FSK).
#                      Reads panel_d_gi_results_AC6only.json. Strong hypothesis
#                      (AC6 is the sole Gαi-inhibited isoform). R² = 0.67.
# 'three_eps_locked'-> Three-ε mechanistic fit (ε_6, ε_7, ε_9 free), β = 0,
#                      γ_FSK locked. 4 free params. Reads
#                      panel_d_gi_results_gammaLocked.json. ε_9 hits unphysical
#                      bound (>1) because phantom parameter — kept for reference.
# 'per_bin_eps'     -> Descriptive per-PE-A-bin ε fit. Each bin's own ε against
#                      y(DA) = 1 - ε · ρ_DRD2(DA). Best visual tracking, no
#                      AC-isoform interpretation.
# 'pchip'           -> monotone-aware PCHIP splines through data (visual only).
RIGHT_OVERLAY_MODE = 'two_eps'

PEA_MIN_OVERLAY = 400.0   # PE-A floor for "DRD2 surface present" (used by RIGHT panel)
LEFT_PE_A_BIN_IDX = 3     # bin index for LEFT panel: PE-A ≈ 55 (essentially no
                          # DRD2 → pure FSK plateau, no Gi confound). Chosen as
                          # the lowest bin where WT shows a stable monotonic
                          # curve; bin 17 (idx 2) is noisier at DA=0.

# Left panel — AC6-KD'd conditions plus a WT (intact AC6) reference.
# Drop error bars from all curves so the WT line reads as smooth.
LEFT_CONDS = [
    'WT (siNT)',
    'AC9 only (siAC6+7)',
    'AC7+AC9 (siAC6)',
    'Triple KD (siAC6+7+9)',
]
LEFT_LABELS = {
    'WT (siNT)':              'WT',
    'AC9 only (siAC6+7)':     'AC9 only',
    'AC7+AC9 (siAC6)':        'AC7+AC9',
    'Triple KD (siAC6+7+9)':  'ΔTriple',
}
LEFT_COLORS = {
    'WT (siNT)':              '#E8792B',   # warm orange — AC6-present reference
    'AC9 only (siAC6+7)':     '#7570b3',
    'AC7+AC9 (siAC6)':        '#1f77b4',
    'Triple KD (siAC6+7+9)':  '#000000',
}

# Right panel — WT vs ΔAC7 (siAC7), per-PE-A bin, cool/warm split
# Convention: WT (Gi-family baseline) gets the Gi-family blue colormap;
# the AC7 knockdown perturbation gets the contrasting warm (orange/red).
RIGHT_PAIR = [
    ('WT (siNT)',      'WT',           'Blues'),
    ('AC6+AC9 (siAC7)', 'ΔAC7 (siAC7)', 'Oranges'),
]

def get_drd2(cache, cond):
    return {
        'medians':     cache[f'{cond}__medians'],
        'sems':        cache[f'{cond}__sems'],
        'mask':        cache[f'{cond}__mask'],
        'pea_centres': cache[f'{cond}__pea_centres'],
        'conc':        cache[f'{cond}__conc'],
    }

def fmt_dose_axis(ax, conc):
    real = np.asarray([c for c in conc if c > 0], dtype=float); real.sort()
    z = real.min() / 10.0
    ax.set_xscale('log')
    ax.set_xticks([z] + real.tolist())
    ax.set_xticklabels(['0'] + [f'{int(np.floor(np.log10(c)))}' for c in real],
                       fontsize=fs.FONT_SIZE - 1)
    ax.minorticks_off()
    ax.set_xlim(z * 0.5, real.max() * 3)
    return z, real

def per_dose_mean_raw(ext_raw, bin_idx=LEFT_PE_A_BIN_IDX, drift_trace=None):
    """Per-dose Cit/KO at a single LOW-PE-A bin (essentially no DRD2 surface,
    so the signal is the pure forskolin-driven AC plateau without DRD2-Gi
    inhibition). Default bin_idx = 3 → PE-A ≈ 55.

    If `drift_trace` is provided (per-dose multiplicative drift factors,
    normalized so drift_trace[0] = 1), the trace is divided out — same
    spirit as the per-row linear-FSK-drift correction used in Fig 2_4
    (old Fig 2b). See methods_docs/Fig2_4_perdate_rescale_summary.md.
    """
    med = ext_raw['raw_medians']
    sem = ext_raw['raw_sems']
    j   = bin_idx
    if j >= med.shape[1]:
        return (np.full(med.shape[0], np.nan),
                np.full(med.shape[0], np.nan))
    y = np.asarray(med[:, j], dtype=float)
    e = np.asarray(sem[:, j], dtype=float) if sem is not None else None
    if drift_trace is not None:
        df = np.asarray(drift_trace, dtype=float)
        ok = np.isfinite(df) & (df > 0)
        y = np.where(ok, y / df, y)
        if e is not None:
            e = np.where(ok, e / df, e)
    return y, e

def estimate_drift_trace(cache_raw, ref_cond='Triple KD (siAC6+7+9)',
                         bin_idx=LEFT_PE_A_BIN_IDX):
    """Estimate per-dose multiplicative FSK drift from a reference condition.

    ANCHORED AT THE LAST DOSE (highest DA, read last in the row), per the
    Fig 2_4 / old Fig 2b convention: FSK builds up across the first wells
    of each row and reaches near-plateau by the last well.

    Returns drift_trace such that trace[-1] = 1.

    NOTE: This is a single drift trace estimated from one reference
    condition (default: Triple KD). Strict per-plate (per-replicate)
    correction would estimate drift from each plate's own low-PE-A bin,
    but per-plate data isn't in the aggregated cache — would require
    re-extracting from raw flow .npy files. See `per_condition_drift_trace`
    below for a per-condition approximation usable with current data.
    """
    med = cache_raw[f'{ref_cond}__raw_medians']
    ref_last = med[-1, bin_idx]
    if not np.isfinite(ref_last) or ref_last <= 0:
        return np.ones(med.shape[0])
    return med[:, bin_idx] / ref_last

def per_condition_drift_trace(cache_raw, cond, bin_idx=LEFT_PE_A_BIN_IDX):
    """Per-condition drift estimate: that condition's own low-PE-A trace
    anchored at the last dose. Closer to a per-replicate correction than
    the universal Triple-derived trace, because each condition's plates
    contribute to its own drift estimate (without mixing with other
    conditions' plate timings).
    """
    med = cache_raw[f'{cond}__raw_medians']
    last = med[-1, bin_idx]
    if not np.isfinite(last) or last <= 0:
        return np.ones(med.shape[0])
    return med[:, bin_idx] / last

def get_drd2_raw(cache_raw, cond):
    return {
        'raw_medians': cache_raw[f'{cond}__raw_medians'],
        'raw_sems':    cache_raw[f'{cond}__raw_sems'],
        'pea_centres': cache_raw[f'{cond}__pea_centres'],
        'conc':        cache_raw[f'{cond}__conc'],
    }

def plot_left(ax, cache_raw, REPORTER_BG, DENOM):
    """Left panel: low-PE-A (no DRD2 surface) Cit/KO ratios per condition,
    drift-corrected. Each condition uses its OWN low-PE-A trace as the
    per-dose drift estimate (per-condition approximation of the
    per-replicate correction Jan asked for). Closer to per-plate than
    a universal Triple-derived trace.
    """
    bg = tuple(0.08 * c + 0.92 for c in mpl.colors.to_rgb(fs.COLOR_GI))
    ax.set_facecolor(bg)
    ext0 = get_drd2_raw(cache_raw, LEFT_CONDS[0])
    z, _real = fmt_dose_axis(ax, ext0['conc'])
    FSK_CEILING = REPORTER_BG + DENOM   # ≈ 20.74 (Fig 3 normalization choice)

    # Reference: instrument background
    ax.axhline(REPORTER_BG, color='#888', lw=0.5, ls=':', alpha=0.7, zorder=1)
    ax.text(z * 0.6, REPORTER_BG, ' background',
            ha='left', va='bottom', fontsize=fs.FONT_SIZE - 2,
            color='#666', style='italic')

    for cond in LEFT_CONDS:
        ext = get_drd2_raw(cache_raw, cond)
        # Per-condition drift trace (each condition's own low-PE-A trace)
        drift_trace = per_condition_drift_trace(cache_raw, cond)
        ys, es = per_dose_mean_raw(ext, drift_trace=drift_trace)
        x = np.where(np.asarray(ext['conc']) > 0,
                     np.asarray(ext['conc'], float), z)
        ok = np.isfinite(ys)
        if ok.sum() < 2: continue
        color = LEFT_COLORS[cond]
        is_wt = (cond == 'WT (siNT)')
        # SEM band (no error-bar whiskers — Jan finds them visually noisy)
        if es is not None:
            sem_safe = np.where(np.isfinite(es), es, 0)
            ax.fill_between(x[ok], ys[ok] - sem_safe[ok], ys[ok] + sem_safe[ok],
                            color=color, alpha=0.18, lw=0,
                            zorder=2 if is_wt else 1)
        # Line + markers
        ax.plot(x[ok], ys[ok], '-o', color=color,
                ms=2.5 if is_wt else 2.2,
                lw=fs.LINE_WIDTH * (1.4 if is_wt else 1.0),
                mew=0, alpha=0.95,
                label=LEFT_LABELS[cond], zorder=4 if is_wt else 3)

    # ylim accommodates the drift-corrected WT plateau (~18-19) plus a bit
    # of headroom; FSK_CEILING ≈ 20.74 sits near the top.
    ax.set_ylim(0, 22)
    ax.set_yticks([0, 5, 10, 15, 20])
    ax.set_title('AC6-KD’d → FSK\nresponse collapses',
                 color=fs.COLOR_GI, fontsize=fs.FONT_SIZE, pad=2)
    ax.set_ylabel('Cit/KO ratio (unnormalized)', labelpad=2)
    ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1)
    # Legend squeezed in the empty zone between WT (~18) and the AC6-KD'd
    # cluster (~5) — centered around y=12 in data coords. Two columns to
    # stay narrow; no FSK-induction annotation since the curves speak for
    # themselves.
    ax.legend(loc='center', fontsize=fs.FONT_SIZE - 1.5,
              handlelength=1.2, handletextpad=0.3, borderaxespad=0.3,
              labelspacing=0.2, ncol=2, columnspacing=0.8,
              bbox_to_anchor=(0.55, 0.55), frameon=False)

def plot_right(ax, cache, REPORTER_BG, DENOM, gi_fit=None,
               extra_drift_trace=None):
    """WT vs ΔAC7, per-PE-A bin, warm-orange (WT) vs cool-blue (siAC7).
    Each curve normalized to own DA=0 plateau. Model curves (cleaned Gi fit)
    overlaid as solid lines if `gi_fit` provided.

    `extra_drift_trace` (TEST option, default None): per-dose multiplicative
    drift factors (length = n doses, normalized so [0]=1). When provided,
    each row's per-dose value is divided by the trace before own-vehicle
    normalization. This is on TOP of the per-row linear FSK-drift correction
    already baked into `panel_4b_drd2fsk.npz`. Use to test whether further
    Triple-derived drift correction tightens the fit.
    """
    bg = tuple(0.08 * c + 0.92 for c in mpl.colors.to_rgb(fs.COLOR_GI))
    ax.set_facecolor(bg)
    ext0 = get_drd2(cache, RIGHT_PAIR[0][0])
    z, _real = fmt_dose_axis(ax, ext0['conc'])

    # Use only mid-to-high PE-A bins (DRD2 surface on)
    pea_centres = np.asarray(ext0['pea_centres'])
    bin_keep_idx = np.where(pea_centres >= PEA_MIN_OVERLAY)[0]
    pea_for_color = pea_centres[bin_keep_idx]
    norm_color = mcolors.LogNorm(vmin=pea_for_color.min(),
                                 vmax=pea_for_color.max())

    # Reference: own-vehicle = 1.0
    ax.axhline(1.0, color='#666', lw=0.6, ls='--', alpha=0.85, zorder=2)

    # Curve overlay — either model fit (κ_K test variant) or PCHIP smoother.
    # Mode is set by RIGHT_OVERLAY_MODE module-level flag.
    real_doses = np.asarray([c for c in ext0['conc'] if c > 0], dtype=float)
    da_smooth = np.logspace(np.log10(real_doses.min() / 3),
                            np.log10(real_doses.max() * 3), 60)

    # Lazy-load only what's needed
    if RIGHT_OVERLAY_MODE == 'two_eps':
        with open(EXTRACT / 'panel_d_gi_results_2eps.json') as fh:
            two_fit = json.load(fh)
        from fit_panel_d_gi_2eps import predict_2eps
        from fit_panel_d_gi import fractions
        TWO_DFSK  = two_fit['free_params']['D_FSK']
        TWO_EPS6  = two_fit['free_params']['eps6']
        TWO_EPS7  = two_fit['free_params']['eps7']
        TWO_GAMMA = two_fit['locked_params']['gamma_fsk']
    elif RIGHT_OVERLAY_MODE == 'ac6_only':
        with open(EXTRACT / 'panel_d_gi_results_AC6only.json') as fh:
            ac6_fit = json.load(fh)
        from fit_panel_d_gi_AC6only import predict_ac6only
        from fit_panel_d_gi import fractions
        AC6_DFSK  = ac6_fit['free_params']['D_FSK']
        AC6_EPS6  = ac6_fit['free_params']['eps6']
        AC6_GAMMA = ac6_fit['free_params']['gamma_fsk']
    elif RIGHT_OVERLAY_MODE == 'three_eps_locked':
# PROVENANCE NOTE (added 30 Nov 2026, behaviour deliberately unchanged).
# This loads the 3-eps fit (eps6 1.0896, eps7 0.5500, eps9 1.4032). Supplementary
# Table 11 describes eps9 as fixed at zero for Figures 5F and 6; the published
# figures were in fact produced with the values in this file. Re-running with
# eps9 = 0 changes Figure 5F's R2 from 0.881 to 0.884 and shifts the eMSN
# plateaus in Figure 6 panels D and E; panel C is unchanged and no qualitative
# feature moves. Left as published so this code reproduces the figures exactly.
# See PARAMETER_PROVENANCE.md.
        with open(EXTRACT / 'panel_d_gi_results_gammaLocked.json') as fh:
            three_fit = json.load(fh)
        from fit_panel_d_gi import predict, fractions
        TE_DFSK  = three_fit['free_params']['D_FSK']
        TE_EPS6  = three_fit['free_params']['eps6']
        TE_EPS7  = three_fit['free_params']['eps7']
        TE_EPS9  = three_fit['free_params']['eps9']
        TE_GAMMA = three_fit['locked_params']['gamma_fsk']
        TE_BETA  = three_fit['locked_params'].get('beta', 0.0)
    elif RIGHT_OVERLAY_MODE == 'per_bin_eps':
        # Lock DRD2 binding params from Fig 2c (same as panel_bcd_unified.py)
        with open(EXTRACT / 'Fig2c_DRD2_params.json') as fh:
            fig2c_d2 = json.load(fh)
        def _v(p): return float(p['value']) if isinstance(p, dict) else float(p)
        p_gi = {k: _v(v) for k, v in fig2c_d2['baseline']['params'].items()
                if not k.startswith('cf_')}
        Kd_d2 = p_gi['Kd']; nR_d2 = p_gi['n']; rho0_d2 = p_gi.get('rho0', 0.0)

        def rho_drd2(DA):
            DA = np.asarray(DA, dtype=float)
            DA_n = np.power(np.maximum(DA, 0), nR_d2)
            Kd_n = Kd_d2 ** nR_d2
            occ = np.where(DA > 0, DA_n / (DA_n + Kd_n), 0.0)
            return rho0_d2 + (1 - rho0_d2) * occ

        from scipy.optimize import least_squares
    else:
        from scipy.interpolate import PchipInterpolator   # only used in pchip mode

    for cond, label, cmap_name in RIGHT_PAIR:
        cmap = mpl.colormaps.get_cmap(cmap_name)
        ext = get_drd2(cache, cond)
        med  = ext['medians']
        mask = ext['mask']
        conc = ext['conc']
        zero_idx = list(conc).index(0.0)

        for j_pos, j in enumerate(bin_keep_idx):
            row = med[:, j].astype(float).copy()
            msk = mask[:, j]
            # Optional per-dose drift correction (Triple-derived)
            if extra_drift_trace is not None:
                df = np.asarray(extra_drift_trace, dtype=float)
                ok_df = np.isfinite(df) & (df > 0)
                row = np.where(ok_df, row / df, row)
            good = msk & np.isfinite(row)
            if good.sum() < 3: continue
            y0 = row[zero_idx] if msk[zero_idx] and np.isfinite(row[zero_idx]) else np.nan
            if not np.isfinite(y0) or y0 <= 0: continue
            y_norm = row / y0
            x = np.where(np.asarray(conc) > 0, np.asarray(conc, float), z)
            ok = np.isfinite(y_norm)
            if ok.sum() < 2: continue
            t = norm_color(pea_centres[j])
            color = cmap(0.4 + 0.55 * t)
            # Data: markers
            ax.plot(x[ok], y_norm[ok], 'o', color=color,
                    ms=2.4, mew=0, alpha=0.95, zorder=4)

            if RIGHT_OVERLAY_MODE == 'two_eps':
                # 2-ε mechanistic fit (ε_9 = 0 locked on identifiability grounds)
                F6, F7, F9 = fractions(cond, TWO_GAMMA)
                y_curve = np.array([
                    predict_2eps(da, pea_centres[j], F6, F7, F9,
                                 TWO_DFSK, TWO_EPS6, TWO_EPS7)
                    for da in da_smooth
                ])
                ax.plot(da_smooth, y_curve, '-',
                        color=color, lw=fs.LINE_WIDTH, alpha=0.9, zorder=3)
            elif RIGHT_OVERLAY_MODE == 'ac6_only':
                # Mechanistic AC6-only Gi inhibition (ε_7 = ε_9 = 0 enforced)
                F6, F7, F9 = fractions(cond, AC6_GAMMA)
                y_curve = np.array([
                    predict_ac6only(da, pea_centres[j], F6, F7, F9,
                                    AC6_DFSK, AC6_EPS6)
                    for da in da_smooth
                ])
                ax.plot(da_smooth, y_curve, '-',
                        color=color, lw=fs.LINE_WIDTH, alpha=0.9, zorder=3)
            elif RIGHT_OVERLAY_MODE == 'three_eps_locked':
                # Three-ε mechanistic fit (β = 0, γ_FSK locked at panel-b's γ_Gs)
                F6, F7, F9 = fractions(cond, TE_GAMMA)
                y_curve = np.array([
                    predict(da, pea_centres[j], F6, F7, F9,
                            TE_DFSK, TE_EPS6, TE_EPS7, TE_EPS9, TE_BETA)
                    for da in da_smooth
                ])
                ax.plot(da_smooth, y_curve, '-',
                        color=color, lw=fs.LINE_WIDTH, alpha=0.9, zorder=3)
            elif RIGHT_OVERLAY_MODE == 'per_bin_eps':
                # Per-PE-A-bin ε fit:  y(DA) = 1 - ε · ρ_DRD2(DA)
                rho_d = rho_drd2(np.asarray(conc, dtype=float)[ok])
                y_d   = y_norm[ok]
                if len(y_d) < 4:
                    continue
                try:
                    r = least_squares(lambda p: (1 - p[0] * rho_d) - y_d,
                                      [0.5], bounds=([0.0], [1.0]))
                    eps_bin = float(r.x[0])
                except Exception:
                    continue
                # Smooth model curve, with the DA=0 point anchored on the
                # left tick (z) so the curve visually reaches it.
                y_curve = 1 - eps_bin * rho_drd2(da_smooth)
                y_zero  = 1 - eps_bin * rho_drd2(0.0)
                x_full = np.concatenate([[z], da_smooth])
                y_full = np.concatenate([[y_zero], y_curve])
                ax.plot(x_full, y_full, '-',
                        color=color, lw=fs.LINE_WIDTH, alpha=0.9, zorder=3)
            else:
                # PCHIP spline (visual only)
                x_pts = x[ok]; y_pts = y_norm[ok]
                order = np.argsort(x_pts)
                xs = x_pts[order]; ys = y_pts[order]
                uniq_x, idx_uniq = np.unique(xs, return_index=True)
                uniq_y = ys[idx_uniq]
                if len(uniq_x) >= 3:
                    try:
                        spline = PchipInterpolator(uniq_x, uniq_y, extrapolate=False)
                        da_in_range = da_smooth[(da_smooth >= uniq_x.min()) &
                                                (da_smooth <= uniq_x.max())]
                        ax.plot(da_in_range, spline(da_in_range), '-',
                                color=color, lw=fs.LINE_WIDTH, alpha=0.9, zorder=3)
                    except Exception:
                        pass

    ax.set_ylim(0, 1.15)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title('ΔAC7 deepens DRD2 inhibition\n(loss of Gβγ)',
                 color=fs.COLOR_GI, fontsize=fs.FONT_SIZE, pad=2)
    ax.set_ylabel('Normalized cAMP', labelpad=2)
    ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1)

    # Two side-by-side colorbar swatches.
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes
    cax_wt = inset_axes(ax, width="3.5%", height="40%", loc='lower left',
                        bbox_to_anchor=(0.10, 0.16, 1, 1),
                        bbox_transform=ax.transAxes, borderpad=0)
    cax_si = inset_axes(ax, width="3.5%", height="40%", loc='lower left',
                        bbox_to_anchor=(0.22, 0.16, 1, 1),
                        bbox_transform=ax.transAxes, borderpad=0)
    sm_wt = ScalarMappable(cmap=mpl.colormaps.get_cmap('Blues'),
                           norm=norm_color); sm_wt.set_array([])
    sm_si = ScalarMappable(cmap=mpl.colormaps.get_cmap('Oranges'),
                           norm=norm_color); sm_si.set_array([])
    cb_wt = plt.colorbar(sm_wt, cax=cax_wt)
    cb_si = plt.colorbar(sm_si, cax=cax_si)
    used = [t for t in [600, 2000, 8000]
            if pea_for_color.min() <= t <= pea_for_color.max()]
    if not used:
        used = [int(round(pea_for_color.min())), int(round(pea_for_color.max()))]
    cb_wt.ax.yaxis.set_major_locator(mticker.FixedLocator(used))
    cb_wt.ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f'{int(v)}'))
    cb_wt.ax.minorticks_off()
    cb_wt.ax.tick_params(labelsize=fs.FONT_SIZE - 2, length=1.5,
                         labelleft=True, labelright=False, left=True, right=False)
    cb_wt.ax.yaxis.set_label_position('left')
    cb_wt.ax.yaxis.set_ticks_position('left')

    cb_si.ax.yaxis.set_major_locator(mticker.FixedLocator(used))
    cb_si.ax.set_yticklabels([])
    cb_si.ax.minorticks_off()
    cb_si.ax.tick_params(length=0)

    # Condition labels above the swatches — closer together, lower, and
    # slightly to the right; no bold weight (cleaner visual).
    ax.text(0.115, 0.575, 'WT', transform=ax.transAxes,
            ha='center', va='bottom',
            fontsize=fs.FONT_SIZE - 1, color='#1f4f7f')
    ax.text(0.235, 0.575, 'ΔAC7', transform=ax.transAxes,
            ha='center', va='bottom',
            fontsize=fs.FONT_SIZE - 1, color='#bb5210')

USE_V3_CACHE = False  # default: canonical pipeline (`Fig2_6/_shared_extraction/`)
                      # output. Methodologically identical to Fig 2_4a's
                      # per-date rescaling. v2-style extractions match the
                      # locked Fig 2c DRD2 Kd because both were calibrated
                      # in the same data frame.
                      # Set to True to use the v3 per-plate variant
                      # (extract_panel_d_raw.py); kept available for
                      # reproducibility / sensitivity analysis.

def main():
    fs.apply_style()
    if USE_V3_CACHE and (EXTRACT / 'panel_4b_drd2fsk_v3.npz').exists():
        cache_norm = np.load(EXTRACT / 'panel_4b_drd2fsk_v3.npz', allow_pickle=False)
        cache_raw  = np.load(EXTRACT / 'panel_4b_drd2fsk_raw_v3.npz', allow_pickle=False)
        meta_path  = EXTRACT / 'panel_4b_meta_v3.json'
        print('Loaded v3 caches (per-plate per-row drift correction)')
    else:
        cache_norm = np.load(EXTRACT / 'panel_4b_drd2fsk.npz', allow_pickle=False)
        cache_raw  = np.load(EXTRACT / 'panel_4b_drd2fsk_raw.npz', allow_pickle=False)
        meta_path  = EXTRACT / 'panel_4b_meta.json'
        print('Loaded v2 caches (legacy)')
    with open(meta_path) as f:
        meta = json.load(f)
    REPORTER_BG = float(meta['REPORTER_BG'])
    DENOM = float(meta['DENOM'])
    print(f'REPORTER_BG = {REPORTER_BG:.3f},  DENOM = {DENOM:.3f}')
    print(f'FSK ceiling = REPORTER_BG + DENOM = {REPORTER_BG + DENOM:.2f}')

    # Cleaned panel-d Gi fit (γ_FSK = γ_Gs locked) for model overlay on right panel
    gi_path = EXTRACT / 'panel_d_gi_results_gammaLocked.json'
    gi_fit = None
    if gi_path.exists():
        with open(gi_path) as f:
            gi_fit = json.load(f)
        print(f'Loaded Gi fit: ε₆={gi_fit["free_params"]["eps6"]:+.3f} '
              f'ε₇={gi_fit["free_params"]["eps7"]:+.3f} '
              f'ε₉={gi_fit["free_params"]["eps9"]:+.3f}  '
              f'(fit set R² = {gi_fit["fit_metrics"]["global_r2"]:+.3f})')

    plt.rcParams['figure.constrained_layout.use'] = False
    # Half-canvas width × panel-b height. 6.2 cm (2/5) was too tight for
    # the dense annotations (long titles, in-panel legend, two inset
    # colorbars on the right sub-panel). 8.5 × 4.49 cm gives ~3.7 cm per
    # sub-panel — readable while still compact. Row label + title dropped
    # (Affinity adds them at composition time).
    W_CM, H_CM = 8.5, 4.49
    fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))

    LMARGIN, RMARGIN = 0.10, 0.96
    gs = fig.add_gridspec(
        nrows=1, ncols=2,
        width_ratios=[1, 1],
        wspace=0.55,             # bigger gap so title strings don't overlap
        left=LMARGIN, right=RMARGIN,
        top=0.84, bottom=0.18,
    )
    ax_l = fig.add_subplot(gs[0, 0])
    ax_r = fig.add_subplot(gs[0, 1])

    plot_left(ax_l, cache_raw, REPORTER_BG, DENOM)            # TRULY RAW data
    plot_right(ax_r, cache_norm, REPORTER_BG, DENOM,
               gi_fit=gi_fit)                                  # data + model curves

    out = FIG_OUT / 'panel_4bD_drd2_v2'
    fig.savefig(f'{out}.png', dpi=600, bbox_inches='tight')
    fig.savefig(f'{out}.svg', bbox_inches='tight')
    fig.savefig(f'{out}.pdf', bbox_inches='tight')
    print(f'→ {out}.png/.svg/.pdf  (size: {W_CM} × {H_CM} cm)')

    # ─── TEST RENDER: same panel with EXTRA Triple-derived drift correction
    # applied to the right-panel data (in addition to the per-row correction
    # already baked into panel_4b_drd2fsk.npz). Saved as a separate file
    # so we can compare visually without losing the canonical render.
    extra_drift = estimate_drift_trace(cache_raw)
    fig2 = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))
    gs2 = fig2.add_gridspec(
        nrows=1, ncols=2,
        width_ratios=[1, 1], wspace=0.55,
        left=LMARGIN, right=RMARGIN, top=0.84, bottom=0.18,
    )
    ax_l2 = fig2.add_subplot(gs2[0, 0])
    ax_r2 = fig2.add_subplot(gs2[0, 1])
    plot_left(ax_l2, cache_raw, REPORTER_BG, DENOM)
    plot_right(ax_r2, cache_norm, REPORTER_BG, DENOM,
               gi_fit=gi_fit, extra_drift_trace=extra_drift)
    out2 = FIG_OUT / 'panel_4bD_drd2_v2_TEST_extraDrift'
    fig2.savefig(f'{out2}.png', dpi=600, bbox_inches='tight')
    fig2.savefig(f'{out2}.svg', bbox_inches='tight')
    print(f'→ {out2}.png  (TEST: right panel has extra Triple-derived drift)')
    print(f'   drift trace (per dose): {[f"{v:.3f}" for v in extra_drift]}')

if __name__ == '__main__':
    main()
