#!/usr/bin/env python3
"""
Warm-fit parity scatter restricted to signal-carrying bins (measured >= 0.3).

Same warm fit as fit_on_combos.py (AC-layer parameters fitted on all combo
heatmaps; data/combo_warmfit_params.json), but every bin whose MEASURED cAMP
is below 0.3 is dropped, so R^2 is not propped up by the trivial near-zero
cluster.

Output: panel_e_parity_warm_highsignal.{png,svg} in the bundle root.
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

THRESH = 0.3
N_PE, N_APC = pe.N_PE, pe.N_APC
ORDER = ['WT (siNT)', 'AC6 only (siAC7+9)', 'AC7 only (siAC6+9)',
         'AC9 only (siAC6+7)', 'AC6+AC7 (siAC9)', 'AC6+AC9 (siAC7)',
         'AC7+AC9 (siAC6)', 'Triple KD (siAC6+7+9)']

WF = json.load(open(BUNDLE / 'data' / 'combo_warmfit_params.json'))['free_params']
TH = [WF[k] for k in ['V6', 'V7', 'V9', 'K6', 'K7', 'K9', 'm6', 'm7', 'm9',
                      'b0', 'b6', 'b7', 'b9', 'eps6', 'eps7', 'eps9', 'beta']]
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

# ---- pool finite bins with measured >= THRESH ------------------------------
series = {c: ([], []) for c in ORDER}
for cond in ORDER:
    for DA in pe.DOSES:
        wg = warm_grid(cond, DA).ravel()
        og = np.asarray(pe.get_data(cond, DA), float).ravel()
        m = np.isfinite(wg) & np.isfinite(og) & (og >= THRESH)
        series[cond][0].append(wg[m])
        series[cond][1].append(og[m])

allP = np.concatenate([np.concatenate(series[c][0]) for c in ORDER])
allO = np.concatenate([np.concatenate(series[c][1]) for c in ORDER])
n = allO.size
r2 = 1 - np.sum((allO - allP) ** 2) / np.sum((allO - allO.mean()) ** 2)
rms = float(np.sqrt(np.mean((allO - allP) ** 2)))
print(f'warm, measured >= {THRESH}:  n={n}  R2={r2:.3f}  RMS={rms:.3f}')

# ---- figure ----------------------------------------------------------------
COL = {'WT (siNT)': '#d62728'}
for k, c in zip(ORDER[1:], cm.get_cmap('viridis')(np.linspace(0, 1, 7))):
    COL[k] = c

fig, ax = plt.subplots(figsize=(6.2, 6.5))
LO, HI = -0.05, 1.08
ax.plot([LO, HI], [LO, HI], color='#333333', lw=1.1, zorder=1)
ax.grid(True, color='#e8e8e8', lw=0.6, zorder=0)
ax.set_axisbelow(True)
ax.axhline(THRESH, color='#bbbbbb', lw=0.9, ls='--', zorder=1)

for cond in ORDER:
    P = np.concatenate(series[cond][0])
    O = np.concatenate(series[cond][1])
    ax.scatter(P, O, s=26, color=COL[cond], alpha=0.6, linewidths=0,
               zorder=3, rasterized=True)

ax.set_xlim(LO, HI)
ax.set_ylim(LO, HI)
ax.set_aspect('equal')
ax.set_xlabel('Model prediction  (cAMP, norm.)')
ax.set_ylabel('Measured cAMP  (norm.)')
ax.set_title('Warm fit — signal-carrying bins only (measured ≥ 0.3)', pad=10)

ax.text(0.035, 0.975,
        f'measured ≥ 0.3   n = {n}    R$^2$ = {r2:.3f}    RMS = {rms:.3f}',
        transform=ax.transAxes, va='top', ha='left', fontsize=10,
        bbox=dict(boxstyle='round,pad=0.45', fc='white', ec='#999999',
                  lw=0.8))
ax.text(HI - 0.02, THRESH + 0.015, 'cut: measured = 0.3', ha='right',
        va='bottom', fontsize=8.2, color='#999999', style='italic')

handles = [Line2D([0], [0], marker='o', linestyle='', markersize=7.5,
                  markerfacecolor=COL[c], markeredgecolor='none', label=c)
           for c in ORDER]
leg = ax.legend(handles=handles, loc='lower right', fontsize=8.7,
                frameon=True, handletextpad=0.3, borderpad=0.5,
                labelspacing=0.32)
leg.get_frame().set_edgecolor('#cccccc')
leg.get_frame().set_linewidth(0.8)

out = BUNDLE / 'panel_e_parity_warm_highsignal'
fig.savefig(f'{out}.png', dpi=200)
fig.savefig(f'{out}.svg', dpi=150)
print(f'-> {out}.png / .svg')
