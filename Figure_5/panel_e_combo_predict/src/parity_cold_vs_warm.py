#!/usr/bin/env python3
"""
Side-by-side parity scatter: cold single-curve prediction vs warm combo fit.

Left  : panel-e COLD prediction (every parameter locked from single-receptor
        fits; pe.predict_grid).
Right : WARM fit (AC-layer parameters fitted on all combo heatmaps;
        data/combo_warmfit_params.json, produced by fit_on_combos.py).

Open black rings highlight the bins where AC7 is present (WT, AC7 only,
AC6+AC7, AC7+AC9) AND DRD2 expression is highest (top SNAP-DRD2 row) - the
region where the AC7 Gbeta-gamma coincidence non-linearity appears.

Output: panel_e_parity_cold_vs_warm.{png,svg} in the bundle root.
"""
from __future__ import annotations
import sys, json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import panel_E_combo_predict as pe
BUNDLE = HERE.parent

plt.rcParams.update({'font.size': 10.5, 'axes.titlesize': 12,
                     'axes.labelsize': 11.5, 'xtick.labelsize': 10,
                     'ytick.labelsize': 10, 'svg.fonttype': 'none'})

N_PE, N_APC = pe.N_PE, pe.N_APC
TOPROW = N_APC - 1                                  # highest SNAP-DRD2 row
ORDER = ['WT (siNT)', 'AC6 only (siAC7+9)', 'AC7 only (siAC6+9)',
         'AC9 only (siAC6+7)', 'AC6+AC7 (siAC9)', 'AC6+AC9 (siAC7)',
         'AC7+AC9 (siAC6)', 'Triple KD (siAC6+7+9)']
AC7_PRESENT = {'WT (siNT)', 'AC7 only (siAC6+9)',
               'AC6+AC7 (siAC9)', 'AC7+AC9 (siAC6)'}

# ---- warm-fit parameters ---------------------------------------------------
WF = json.load(open(BUNDLE / 'data' / 'combo_warmfit_params.json'))['free_params']
PNAMES = ['V6', 'V7', 'V9', 'K6', 'K7', 'K9', 'm6', 'm7', 'm9',
          'b0', 'b6', 'b7', 'b9', 'eps6', 'eps7', 'eps9', 'beta']
TH = [WF[k] for k in PNAMES]

FC = np.asarray(pe.F_CONTAM)
CR = pe.CONTAM_RESPONSE

def sensor_vec(D):
    Dn = np.power(np.clip(D, 1e-12, None), pe.N_SENS)
    return pe.Y_MAX * Dn / (Dn + pe.K_SENS ** pe.N_SENS)

def hill_vec(x, K, m):
    xm = np.power(np.clip(x, 1e-12, None), m)
    return xm / (xm + K ** m)

def warm_grid(cond, DA):
    (V6, V7, V9, K6, K7, K9, m6, m7, m9,
     b0, b6, b7, b9, e6, e7, e9, beta) = TH
    F6, F7, F9 = pe.fractions_combo(cond)
    rho_gs = pe.rho(DA, pe.KD_DRD1, pe.NR_DRD1, pe.RHO0_DRD1)
    D_Gs = np.array([pe.PEA_C[j] * rho_gs for j in range(N_PE)])
    s = np.array([pe.s_gi(DA, max((pe.APC_C[i] - pe.APC_BG) * pe.ALPHA_SNAP,
                  0.0)) for i in range(N_APC)])
    c6 = b6 + V6 * hill_vec(D_Gs, K6, m6)
    c7 = b7 + V7 * hill_vec(D_Gs, K7, m7)
    c9 = b9 + V9 * hill_vec(D_Gs, K9, m9)
    c6e = np.maximum(1 - e6 * s, 0.0)[:, None] * c6[None, :]
    c7e = np.maximum(1 - e7 * s, 0.0)[:, None] * c7[None, :] \
        + beta * V7 * s[:, None]
    c9e = np.maximum(1 - e9 * s, 0.0)[:, None] * c9[None, :]
    D_tot = b0 + F6 * c6e + F7 * c7e + F9 * c9e
    y = sensor_vec(D_tot)
    return (1 - FC[None, :]) * y + FC[None, :] * CR

# ---- collect every finite bin ---------------------------------------------
cold, warm, obs, cidx, is_hl = [], [], [], [], []
for k, cond in enumerate(ORDER):
    for DA in pe.DOSES:
        cg = np.asarray(pe.predict_grid(cond, DA), float)
        wg = warm_grid(cond, DA)
        og = np.asarray(pe.get_data(cond, DA), float)
        hl = np.zeros_like(og, bool)
        if cond in AC7_PRESENT:
            hl[TOPROW, :] = True
        for i in range(N_APC):
            for j in range(N_PE):
                if np.isfinite(cg[i, j]) and np.isfinite(og[i, j]):
                    cold.append(cg[i, j]); warm.append(wg[i, j])
                    obs.append(og[i, j]); cidx.append(k)
                    is_hl.append(hl[i, j])
cold = np.array(cold); warm = np.array(warm); obs = np.array(obs)
cidx = np.array(cidx); is_hl = np.array(is_hl)

def stats(pred, mask):
    o, p = obs[mask], pred[mask]
    r2 = 1 - np.sum((o - p) ** 2) / np.sum((o - o.mean()) ** 2)
    return o.size, r2, float(np.sqrt(np.mean((o - p) ** 2)))

for lab, pred in [('COLD', cold), ('WARM', warm)]:
    print(f'{lab}  all: {stats(pred, np.ones_like(is_hl))}   '
          f'AC7+ topDRD2: {stats(pred, is_hl)}')

# ---- figure ----------------------------------------------------------------
COL = {'WT (siNT)': '#d62728'}
for k, c in zip(ORDER[1:], cm.get_cmap('viridis')(np.linspace(0, 1, 7))):
    COL[k] = c
CCOL = np.array([COL[ORDER[k]] for k in cidx], dtype=object)

fig = plt.figure(figsize=(12.4, 6.7))
LO, HI = -0.05, 1.08
axes = [fig.add_axes([0.070, 0.135, 0.405, 0.715]),
        fig.add_axes([0.560, 0.135, 0.405, 0.715])]

PANELS = [('Predicted from single-receptor curves', cold),
          ('Fitted on all combo heatmaps', warm)]

for ax, (title, pred) in zip(axes, PANELS):
    ax.plot([LO, HI], [LO, HI], color='#333333', lw=1.1, zorder=1)
    ax.grid(True, color='#e8e8e8', lw=0.6, zorder=0)
    ax.set_axisbelow(True)

    bg = ~is_hl
    for k, cond in enumerate(ORDER):
        m = bg & (cidx == k)
        ax.scatter(pred[m], obs[m], s=17, color=COL[cond], alpha=0.38,
                   linewidths=0, zorder=3, rasterized=True)
    # highlighted subset: condition-coloured dot + black ring
    for k, cond in enumerate(ORDER):
        m = is_hl & (cidx == k)
        if m.any():
            ax.scatter(pred[m], obs[m], s=30, color=COL[cond], alpha=0.95,
                       linewidths=0, zorder=5, rasterized=True)
    ax.scatter(pred[is_hl], obs[is_hl], s=66, facecolors='none',
               edgecolors='black', linewidths=1.15, zorder=6, rasterized=True)

    ax.set_xlim(LO, HI); ax.set_ylim(LO, HI); ax.set_aspect('equal')
    ax.set_xlabel('Model prediction  (cAMP, norm.)')
    ax.set_title(title, pad=9)

    nA, r2A, rmA = stats(pred, np.ones_like(is_hl))
    nH, r2H, rmH = stats(pred, is_hl)
    ax.text(0.035, 0.975,
            f'all              n={nA}   R$^2$={r2A:.3f}   RMS={rmA:.3f}\n'
            f'AC7+, top DRD2 ($\\bigcirc$)   n={nH}   '
            f'R$^2$={r2H:.3f}   RMS={rmH:.3f}',
            transform=ax.transAxes, va='top', ha='left', fontsize=8.6,
            bbox=dict(boxstyle='round,pad=0.45', fc='white', ec='#999999',
                      lw=0.8))

axes[0].set_ylabel('Measured cAMP  (norm.)')
axes[1].tick_params(labelleft=False)

handles = [Line2D([0], [0], marker='o', linestyle='', markersize=7,
                  markerfacecolor=COL[c], markeredgecolor='none', label=c)
           for c in ORDER]
handles.append(Line2D([0], [0], marker='o', linestyle='', markersize=8,
                      markerfacecolor='none', markeredgecolor='black',
                      markeredgewidth=1.15,
                      label='AC7 present, highest DRD2'))
leg = axes[0].legend(handles=handles, loc='lower right', fontsize=8.2,
                     frameon=True, handletextpad=0.3, borderpad=0.5,
                     labelspacing=0.3)
leg.get_frame().set_edgecolor('#cccccc'); leg.get_frame().set_linewidth(0.8)

fig.text(0.5, 0.965, 'Combo cAMP: single-curve prediction vs fit on all '
         'heatmaps', fontsize=13, fontweight='bold', ha='center', va='top')

out = BUNDLE / 'panel_e_parity_cold_vs_warm'
fig.savefig(f'{out}.png', dpi=200)
fig.savefig(f'{out}.svg', dpi=150)
print(f'-> {out}.png / .svg')
