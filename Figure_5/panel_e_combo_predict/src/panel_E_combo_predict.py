#!/usr/bin/env python3
"""
Panel e — cold combo prediction.

Layout: 8 columns (siAC conditions) × 4 rows (Data/Model × 2 DA values).
        [DA] = 100 nM (top group), [DA] = 100 µM (bottom group).

NO PARAMETERS are fit on combo data. All locks come from sibling-bundle JSONs
copied into local data/ for portability:
  - phase_d6_results.json          → per-AC enzymatic params (panel b D6)
  - sensor_camping1_FSK.json        → cAMPing1 sensor (FSK calibration)
  - Fig2c_DRD1_params.json          → DRD1 receptor binding
  - Fig2c_DRD2_params.json          → DRD2 receptor binding + transducer
  - panel_d_gi_results.json         → ε_6, ε_7, ε_9 (γ_FSK free,  AC6+ only)
  - panel_d_gi_results_gammaLocked.json → ε_6, ε_7, ε_9 (γ_FSK = γ_Gs locked)

Switch GAMMA_MODE below to swap which Gi fit feeds the prediction.
"""
from __future__ import annotations
import sys
import json
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.cm import ScalarMappable
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DATA = BUNDLE / 'data'

sys.path.insert(0, str(HERE))
import figure_style as fs  # noqa  (local copy in this bundle)
fs.apply_style()

# Choose which panel-d Gi fit to use:
#   'locked' → ε from γ_FSK = γ_Gs ≈ 5.38 fit (recommended; consistent γ across panels)
#   'free'   → ε from γ_FSK ≈ 1.26 fit
GAMMA_MODE = 'locked'

def _val(p):
    if isinstance(p, dict) and 'value' in p:
        return float(p['value'])
    return float(p)

# --- LOCKED PARAMS (all from local data/) -----------------------------------

with open(DATA / 'phase_d6_results.json') as f:
    D6 = json.load(f)
P = D6['params']
B0 = P['b0']
B6, B7, B9 = P['b6'], P['b7'], P['b9']
V6, V7, V9 = P['Vmax6'], P['Vmax7'], P['Vmax9']
K6, K7, K9 = P['Km6'], P['Km7'], P['Km9']
M6, M7, M9 = P['m6'], P['m7'], P['m9']
GAMMA_GS = P['gamma']
K_SENS   = P['K_sens']

with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
Y_MAX = SENS['y_max']
N_SENS = SENS['n_sens']

with open(DATA / 'Fig2c_DRD1_params.json') as f:
    DRD1P = json.load(f)
PD1 = DRD1P['baseline']['params']
KD_DRD1, NR_DRD1, RHO0_DRD1 = _val(PD1['Kd']), _val(PD1['n']), _val(PD1['rho0'])

with open(DATA / 'Fig2c_DRD2_params.json') as f:
    DRD2P = json.load(f)
PD2 = DRD2P['baseline']['params']
KD_DRD2, NR_DRD2, RHO0_DRD2 = _val(PD2['Kd']), _val(PD2['n']), _val(PD2['rho0'])
KM_DRD2, M_DRD2 = _val(PD2['Km']), _val(PD2['m'])

gi_path = (DATA / 'panel_d_gi_results.json' if GAMMA_MODE == 'free'
           else DATA / 'panel_d_gi_results_gammaLocked.json')
with open(gi_path) as f:
    GIFIT = json.load(f)
EPS6 = GIFIT['free_params']['eps6']
EPS7 = GIFIT['free_params']['eps7']
EPS9 = GIFIT['free_params']['eps9']
BETA = GIFIT['locked_params']['beta']
GAMMA_FSK = (GIFIT['free_params']['gamma_fsk'] if GAMMA_MODE == 'free'
             else GIFIT['locked_params']['gamma_fsk'])

COMBO = np.load(DATA / 'combo_data.npz')
with open(DATA / 'combo_meta.json') as f:
    META = json.load(f)
N_PE = META['N_PE']; N_APC = META['N_APC']
PEA_C = np.asarray(META['pea_centres'])
APC_C = np.asarray(META['apc_centres'])
PEA_E = np.asarray(META['pea_edges'])
APC_E = np.asarray(META['apc_edges'])
F_CONTAM = np.asarray(META['f_contam'])
CONTAM_RESPONSE = META['CONTAM_RESPONSE']
DOSES = META['doses']

# qPCR retentions
QPCR_RETAIN = {
    'WT (siNT)':                   (1.00, 1.00, 1.00),
    'AC6 only (siAC7+9)':          (1.00, 0.50, 0.29),
    'AC7 only (siAC6+9)':          (0.48, 1.00, 0.26),
    'AC9 only (siAC6+7)':          (0.43, 0.62, 1.00),
    'AC6+AC7 (siAC9)':             (1.00, 1.00, 0.32),
    'AC6+AC9 (siAC7)':             (1.00, 0.38, 1.00),
    'AC7+AC9 (siAC6)':             (0.30, 1.00, 1.00),
    'Triple KD (siAC6+7+9)':       (0.30, 0.38, 0.32),
}
# CORRECTED 24 Nov 2026 from 0.634/0.139/0.227, which was not reproducible from
# any qPCR record. These are the documented WT fractions (n = 7, Fig. 5A).
F6_WT, F7_WT, F9_WT = 0.656, 0.113, 0.231
ALPHA_SNAP = 3.48
APC_BG = 297.0

# Column order (matches panel b/c: WT, singletons, all-Δ, then doubles)
COND_ORDER = [
    'WT (siNT)',
    'AC6 only (siAC7+9)',
    'AC7 only (siAC6+9)',
    'AC9 only (siAC6+7)',
    'Triple KD (siAC6+7+9)',
    'AC6+AC7 (siAC9)',
    'AC6+AC9 (siAC7)',
    'AC7+AC9 (siAC6)',
]
# Δ-style condition labels (replaces "KD" with Δ)
COND_LABELS = {
    'WT (siNT)':              ('WT',         '(siNT)'),
    'AC6 only (siAC7+9)':     ('AC6 only',   '(ΔAC7+9)'),
    'AC7 only (siAC6+9)':     ('AC7 only',   '(ΔAC6+9)'),
    'AC9 only (siAC6+7)':     ('AC9 only',   '(ΔAC6+7)'),
    'AC6+AC7 (siAC9)':        ('AC6+AC7',    '(ΔAC9)'),
    'AC6+AC9 (siAC7)':        ('AC6+AC9',    '(ΔAC7)'),
    'AC7+AC9 (siAC6)':        ('AC7+AC9',    '(ΔAC6)'),
    'Triple KD (siAC6+7+9)':  ('ΔTriple',    '(all Δ)'),
}

# Two DA doses for the figure (top + bottom groups)
DOSE_GROUPS = [
    (1e-7, 'Dopamine 100 nM'),
    (1e-4, 'Dopamine 100 µM'),
]

# --- MODEL -----------------------------------------------------------------

def fractions_combo(cond):
    r6, r7, r9 = QPCR_RETAIN[cond]
    return F6_WT * r6 ** GAMMA_GS, F7_WT * r7 ** GAMMA_GS, F9_WT * r9 ** GAMMA_GS

def hill(x, K, m):
    if x <= 0 or K <= 0:
        return 0.0
    return x ** m / (x ** m + K ** m)

def rho(DA, Kd, n, rho0):
    if DA <= 0:
        return rho0
    return rho0 + (1 - rho0) * DA ** n / (DA ** n + Kd ** n)

def s_gi(DA, tau):
    r = rho(DA, KD_DRD2, NR_DRD2, RHO0_DRD2)
    D = max(tau, 0.0) * r
    if D <= 0 or KM_DRD2 <= 0:
        return 0.0
    return D ** M_DRD2 / (D ** M_DRD2 + KM_DRD2 ** M_DRD2)

def sensor(D):
    if D <= 0:
        return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_combo(DA, tau_drd1, tau_drd2, F6, F7, F9):
    rho_gs = rho(DA, KD_DRD1, NR_DRD1, RHO0_DRD1)
    D_Gs = tau_drd1 * rho_gs
    s_gi_v = s_gi(DA, tau_drd2)
    c6 = B6 + V6 * hill(D_Gs, K6, M6)
    c7 = B7 + V7 * hill(D_Gs, K7, M7)
    c9 = B9 + V9 * hill(D_Gs, K9, M9)
    c6e = c6 * max(1 - EPS6 * s_gi_v, 0.0)
    c7e = c7 * max(1 - EPS7 * s_gi_v, 0.0) + BETA * V7 * s_gi_v
    c9e = c9 * max(1 - EPS9 * s_gi_v, 0.0)
    D_tot = B0 + F6 * c6e + F7 * c7e + F9 * c9e
    return sensor(D_tot)

def predict_grid(cond, DA):
    F6, F7, F9 = fractions_combo(cond)
    grid = np.full((N_APC, N_PE), np.nan)
    for i in range(N_APC):
        tau_drd2 = max((APC_C[i] - APC_BG) * ALPHA_SNAP, 0.0)
        for j in range(N_PE):
            tau_drd1 = PEA_C[j]
            y = predict_combo(DA, tau_drd1, tau_drd2, F6, F7, F9)
            fc = F_CONTAM[j]
            grid[i, j] = (1 - fc) * y + fc * CONTAM_RESPONSE
    return grid

def get_data(cond, DA):
    arr = np.asarray(DOSES)
    di = int(np.argmin(np.abs(arr - DA)))
    return np.asarray(COMBO[f'{cond}__{di}__grid'])

def per_panel_r2(obs, pred):
    of = obs.flatten(); pf = pred.flatten()
    msk = np.isfinite(of) & np.isfinite(pf)
    if msk.sum() <= 5 or of[msk].var() <= 0:
        return float('nan')
    return 1 - np.sum((of[msk] - pf[msk])**2) / np.sum((of[msk] - of[msk].mean())**2)

# --- FIGURE ----------------------------------------------------------------

def main():
    n_conds = len(COND_ORDER)        # 8
    n_groups = len(DOSE_GROUPS)      # 2 DA values
    n_rows = 2 * n_groups            # 4 (Data/Model per DA group)

    # Resized 2026-05-04 from 22.0 × 11.5 → 16.0 × 8.4 (thesis-canvas size).
    # Aspect ratio essentially preserved (1.913 → 1.905, ~0.4% difference)
    # so all in-figure proportions (heatmap squares, gaps, colorbar width)
    # scale uniformly. Arial 7pt font preserved via figure_style.apply_style().
    W_CM = 16.0
    H_CM = 8.4
    fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))

    # 4 plot rows + 1 narrow colorbar col + 1 narrow leftmost col for "[DA]=" label
    # Use add_axes with manual positions for clean layout control
    # Layout constants (figure-relative coordinates)
    LEFT_PAD       = 0.030      # left margin (just for "Data"/"Model" labels)
    # widened 22 Nov 2026 from 0.025: the y tick labels added to the leftmost column
    # need room between the row label and the first panel
    ROW_LABEL_W    = 0.047      # "Data" / "Model" row labels + y tick labels
    CBAR_W         = 0.014
    CBAR_PAD       = 0.012
    RIGHT_PAD      = 0.060      # right margin (room for colorbar + ticks)
    TOP_PAD        = 0.110      # room for column titles + dopamine header
    BOTTOM_PAD     = 0.07       # room for x-axis label
    GROUP_GAP      = 0.055      # vertical gap between [DA] groups (room for the 2nd dopamine label)
    DOPAMINE_HDR_H = 0.022      # height reserved for dopamine = X header above each group

    plot_left  = LEFT_PAD + ROW_LABEL_W
    plot_right = 1.0 - RIGHT_PAD
    plot_top   = 1.0 - TOP_PAD
    plot_bot   = BOTTOM_PAD
    plot_w     = plot_right - plot_left
    plot_h     = plot_top - plot_bot

    col_w = plot_w / n_conds * 0.97
    col_pad = plot_w / n_conds * 0.03
    # Two groups, each with 2 rows (Data/Model). The Dopamine = X header takes
    # DOPAMINE_HDR_H above each group; only the FIRST group's header is below
    # the column titles (which sit above row 0). The 2nd group's header lives
    # in the GROUP_GAP between the two groups.
    group_h = (plot_h - GROUP_GAP) / n_groups
    sub_h = group_h * 0.48
    sub_pad_within = group_h * 0.04

    extent = [PEA_E[0], PEA_E[-1], APC_E[0], APC_E[-1]]
    XLIM = (PEA_E[0], PEA_E[-1])
    YLIM = (APC_E[0], APC_E[-1])
    norm_v = mcolors.Normalize(vmin=0.0, vmax=0.85)

    # NaN colour: light gray
    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad(color='#dcdcdc')

    per_cond_results = {}
    im_pred = None

    # SNAP-DRD2 expression label (left edge, spans full plot height)
    fig.text(LEFT_PAD * 0.4, (plot_top + plot_bot) / 2,
             'SNAP-DRD2 expression (log$_{10}$ a.u.)',
             ha='center', va='center', rotation=90,
             fontsize=fs.FONT_SIZE - 1, color=fs.COLOR_GI)

    # HALO-DRD1 expression label (bottom, spans full plot width)
    fig.text((plot_left + plot_right) / 2, BOTTOM_PAD * 0.45,
             'HALO-DRD1 expression (log$_{10}$ a.u.)',
             ha='center', va='center',
             fontsize=fs.FONT_SIZE - 1, color=fs.COLOR_GS)

    # Axes
    group_tops = []  # remember for separator/header drawing
    group_bots = []
    for gi, (DA, glabel) in enumerate(DOSE_GROUPS):
        group_top = plot_top - gi * (group_h + GROUP_GAP)
        group_bot = group_top - group_h
        group_tops.append(group_top)
        group_bots.append(group_bot)

        # "Dopamine = X" header centered above this group's data row.
        # Top group: place above the column titles, near figure top.
        # Bottom group: place just above its own data row (below the separator line).
        if gi == 0:
            hdr_y = 0.975
        else:
            hdr_y = group_top + 0.012   # just above this group's top edge
        fig.text((plot_left + plot_right) / 2, hdr_y, glabel,
                 ha='center', va='center',
                 fontsize=fs.FONT_SIZE, color='#1a1a1a')

        # Each group has two sub-rows: Data (top) and Model (bottom)
        for ri, kind in enumerate(['Data', 'Model']):
            row_top = group_top - ri * (sub_h + sub_pad_within)
            row_bot = row_top - sub_h

            # Row label "Data" or "Model"
            fig.text(LEFT_PAD + ROW_LABEL_W * 0.18,
                     (row_top + row_bot) / 2,
                     kind,
                     ha='center', va='center', rotation=90,
                     fontsize=fs.FONT_SIZE - 1, color='#333')

            for ci, cond in enumerate(COND_ORDER):
                col_left = plot_left + ci * (col_w + col_pad)
                ax = fig.add_axes([col_left, row_bot, col_w, sub_h])

                if kind == 'Data':
                    arr_raw = get_data(cond, DA)
                    arr = np.ma.masked_invalid(arr_raw)
                else:
                    arr_raw = predict_grid(cond, DA)
                    arr = arr_raw
                ax.imshow(arr, origin='lower', aspect='auto', cmap=cmap,
                          norm=norm_v, extent=extent, interpolation='nearest')
                if kind == 'Model':
                    im_pred = ax.images[-1]
                    obs = get_data(cond, DA)
                    r2 = per_panel_r2(obs, arr_raw)
                    if np.isfinite(r2):
                        ax.text(0.04, 0.97, f'R²={r2:+.2f}',
                                transform=ax.transAxes, ha='left', va='top',
                                fontsize=fs.FONT_SIZE - 2.5, color='white',
                                bbox=dict(boxstyle='round,pad=0.18', fc='black',
                                          alpha=0.65, lw=0))
                    per_cond_results.setdefault(cond, {})[f'DA={DA:.0e}'] = float(r2)

                ax.set_xlim(XLIM); ax.set_ylim(YLIM)
                # Ticks on the outer edges only, matching Fig. 4 so the two figures can be
                # read against each other. Added 22 Nov 2026: the panels previously carried
                # no numbers at all, which left the abundance axes unreadable and gave
                _xt = [t for t in (2.4, 2.9, 3.4) if XLIM[0] <= t <= XLIM[1]]
                _yt = [t for t in (2.5, 3.0, 3.5) if YLIM[0] <= t <= YLIM[1]]
                if ci == 0:
                    ax.set_yticks(_yt)
                    ax.set_yticklabels([f'{v:.1f}' for v in _yt],
                                       fontsize=fs.FONT_SIZE - 2.5)
                    ax.tick_params(axis='y', colors=fs.COLOR_GI, length=1.8, pad=1,
                                   width=0.5)
                else:
                    ax.set_yticks([])
                    ax.tick_params(left=False)
                if gi == n_groups - 1 and kind == 'Model':
                    ax.set_xticks(_xt)
                    ax.set_xticklabels([f'{v:.1f}' for v in _xt],
                                       fontsize=fs.FONT_SIZE - 2.5)
                    ax.tick_params(axis='x', colors=fs.COLOR_GS, length=1.8, pad=1,
                                   width=0.5)
                else:
                    ax.set_xticks([])
                    ax.tick_params(bottom=False)
                # Light gray frame
                for spine in ax.spines.values():
                    spine.set_edgecolor('#bbb')
                    spine.set_linewidth(0.5)

                # Column titles (only on top-most row = group 0, Data row)
                if gi == 0 and ri == 0:
                    main_label, sub_label = COND_LABELS[cond]
                    ax.set_title(f'{main_label}\n{sub_label}',
                                 fontsize=fs.FONT_SIZE - 1, pad=4, color='#222',
                                 bbox=dict(boxstyle='round,pad=0.25', fc='#ececec',
                                           ec='#999', lw=0.4))

    # Horizontal separator line — placed in the upper part of the gap so the
    # "Dopamine = ..." header for the second group sits cleanly below it.
    gap_top = group_bots[0]
    gap_bot = group_tops[1]
    sep_y = gap_top - (gap_top - gap_bot) * 0.30   # closer to top of gap
    sep_line = plt.Line2D([plot_left, plot_right], [sep_y, sep_y],
                          color='#666', lw=0.6, transform=fig.transFigure,
                          zorder=10)
    fig.add_artist(sep_line)

    # Vertical separator lines between each pair of condition columns.
    # Drawn separately for each dopamine group so they don't cross the
    # horizontal separator line.
    for ci in range(1, n_conds):
        sep_x = plot_left + ci * (col_w + col_pad) - col_pad / 2
        for gi in range(n_groups):
            vline = plt.Line2D([sep_x, sep_x],
                               [group_bots[gi], group_tops[gi]],
                               color='#bbb', lw=0.4, transform=fig.transFigure,
                               zorder=10)
            fig.add_artist(vline)

    # Colorbar
    cbar_left = plot_right + CBAR_PAD
    cbar_bot  = plot_bot + plot_h * 0.20
    cbar_height = plot_h * 0.60
    cax = fig.add_axes([cbar_left, cbar_bot, CBAR_W, cbar_height])
    sm = ScalarMappable(cmap='viridis', norm=norm_v)
    sm.set_array([])
    cb = plt.colorbar(sm, cax=cax)
    cb.set_label('Normalized cAMP', fontsize=fs.FONT_SIZE - 1, labelpad=3)
    cb.ax.tick_params(labelsize=fs.FONT_SIZE - 2, length=2)

    # Panel letter removed 21 Nov 2026: this is panel F of Fig. 5 in the
    # manuscript, and the letter is set on the composited canvas, not here.

    out = BUNDLE / f'panel_E_combo_predict_{GAMMA_MODE}'
    # bbox_inches='tight' added 24 Nov 2026: the bottom axis label was being
    # sliced in half at the figure border in the previous exports.
    fig.savefig(f'{out}.png', dpi=300, bbox_inches='tight')
    fig.savefig(f'{out}.svg', bbox_inches='tight')
    fig.savefig(f'{out}.pdf', bbox_inches='tight')
    print(f'\n→ {out}.png/.svg/.pdf')

    # Also save metrics
    print('\nPer-condition R² by DA dose:')
    for cond, dct in per_cond_results.items():
        kvs = '  '.join(f'{k}: {v:+.3f}' for k, v in dct.items())
        print(f'  {cond:<28s}  {kvs}')

    # Pooled across both displayed DA doses (4-dose set saved separately by other run)
    obs_all, pred_all = [], []
    for cond in COND_ORDER:
        for DA, _ in DOSE_GROUPS:
            of = get_data(cond, DA).flatten()
            pf = predict_grid(cond, DA).flatten()
            msk = np.isfinite(of) & np.isfinite(pf)
            obs_all.extend(of[msk]); pred_all.extend(pf[msk])
    obs_all = np.asarray(obs_all); pred_all = np.asarray(pred_all)
    r2g = 1 - np.sum((obs_all - pred_all)**2) / np.sum((obs_all - obs_all.mean())**2)
    rms = float(np.sqrt(np.mean((obs_all - pred_all)**2)))
    print(f'\nPooled R² across the 2 displayed DA doses = {r2g:+.3f}  '
          f'RMS = {rms:.3f}  n = {len(obs_all)}')

    out_dict = {
        'gamma_mode': GAMMA_MODE,
        'gamma_fsk_used': GAMMA_FSK,
        'gamma_gs_panel_b': GAMMA_GS,
        'eps_used': {'eps6': EPS6, 'eps7': EPS7, 'eps9': EPS9, 'beta': BETA},
        'doses_displayed': [DA for DA, _ in DOSE_GROUPS],
        'per_cond_per_dose_r2': per_cond_results,
        'pooled_r2_2dose': float(r2g),
        'pooled_rms_2dose': rms,
        'n_total_2dose': int(len(obs_all)),
    }
    with open(DATA / f'panel_E_results_{GAMMA_MODE}.json', 'w') as f:
        json.dump(out_dict, f, indent=2)

if __name__ == '__main__':
    main()
