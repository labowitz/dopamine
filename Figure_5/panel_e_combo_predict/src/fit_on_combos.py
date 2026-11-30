#!/usr/bin/env python3
"""
Warm fit: fit the panel-e combo model directly on ALL combo heatmaps.

The panel-e figure is a COLD prediction (every parameter locked from single-
receptor fits). Here, instead, the AC-layer parameters of the SAME model are
fitted directly to the 8-condition combo heatmaps:

  free   : per-AC enzymatic block  V6,V7,V9  K6,K7,K9  m6,m7,m9  b6,b7,b9  b0,
           Gi sensitivities  eps6,eps7,eps9,  and  beta (Gbeta-gamma -> AC7).
  fixed  : receptor binding (DRD1/DRD2 dopamine affinity), the cAMPing1 sensor,
           gamma, the qPCR retention -> fraction mapping, contamination.

Objective: ordinary least squares on every finite bin, all 8 conditions x all
7 dopamine doses (the same pool used by the parity scatter). least_squares
therefore directly maximises the pooled R^2 for this parameter set.

Outputs:
  panel_e_parity_scatter_fitted.{png,svg}  - parity scatter of the warm fit
  data/combo_warmfit_params.json           - fitted parameters + metrics
"""
from __future__ import annotations
import sys, json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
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
ORDER = ['WT (siNT)', 'AC6 only (siAC7+9)', 'AC7 only (siAC6+9)',
         'AC9 only (siAC6+7)', 'AC6+AC7 (siAC9)', 'AC6+AC9 (siAC7)',
         'AC7+AC9 (siAC6)', 'Triple KD (siAC6+7+9)']

# ---- precompute everything that does NOT depend on the fitted params -------
FC = np.asarray(pe.F_CONTAM)                       # (N_PE,)
CR = pe.CONTAM_RESPONSE
KS_N, KS_K, Y_MAX = pe.N_SENS, pe.K_SENS, pe.Y_MAX

def sensor_vec(D):
    Dn = np.power(np.clip(D, 1e-12, None), KS_N)
    return Y_MAX * Dn / (Dn + KS_K ** KS_N)

def hill_vec(x, K, m):
    xm = np.power(np.clip(x, 1e-12, None), m)
    return xm / (xm + K ** m)

BLOCKS = []          # one dict per (cond, dose) with fixed arrays + data
for ci, cond in enumerate(ORDER):
    F6, F7, F9 = pe.fractions_combo(cond)
    for DA in pe.DOSES:
        rho_gs = pe.rho(DA, pe.KD_DRD1, pe.NR_DRD1, pe.RHO0_DRD1)
        D_Gs = np.array([pe.PEA_C[j] * rho_gs for j in range(N_PE)])     # (9,)
        s = np.array([pe.s_gi(DA, max((pe.APC_C[i] - pe.APC_BG)
                      * pe.ALPHA_SNAP, 0.0)) for i in range(N_APC)])     # (6,)
        obs = np.asarray(pe.get_data(cond, DA), float)                  # (6,9)
        msk = np.isfinite(obs)
        BLOCKS.append(dict(ci=ci, F6=F6, F7=F7, F9=F9, D_Gs=D_Gs, s=s,
                           obs=obs, msk=msk))

# ---- parametrised model ----------------------------------------------------
PNAMES = ['V6', 'V7', 'V9', 'K6', 'K7', 'K9', 'm6', 'm7', 'm9',
          'b0', 'b6', 'b7', 'b9', 'eps6', 'eps7', 'eps9', 'beta']
THETA0 = np.array([pe.V6, pe.V7, pe.V9, pe.K6, pe.K7, pe.K9,
                   pe.M6, pe.M7, pe.M9, pe.B0,
                   max(pe.B6, 1e-4), pe.B7, max(pe.B9, 1e-4),
                   pe.EPS6, pe.EPS7, pe.EPS9, max(pe.BETA, 1e-3)])
LO = np.array([0, 0, 0,   1, 1, 1,    0.3, 0.3, 0.3,
               0, 0, 0, 0,   0, 0, 0,   0])
HI = np.array([30, 30, 30,  1e4, 1e4, 1e4,   8, 8, 8,
               2, 2, 2, 2,   3, 3, 3,   15])

def grid_theta(blk, th):
    (V6, V7, V9, K6, K7, K9, m6, m7, m9,
     b0, b6, b7, b9, e6, e7, e9, beta) = th
    D_Gs, s = blk['D_Gs'], blk['s']
    c6 = b6 + V6 * hill_vec(D_Gs, K6, m6)          # (9,)
    c7 = b7 + V7 * hill_vec(D_Gs, K7, m7)
    c9 = b9 + V9 * hill_vec(D_Gs, K9, m9)
    gi6 = np.maximum(1 - e6 * s, 0.0)[:, None]     # (6,1)
    gi7 = np.maximum(1 - e7 * s, 0.0)[:, None]
    gi9 = np.maximum(1 - e9 * s, 0.0)[:, None]
    c6e = gi6 * c6[None, :]
    c7e = gi7 * c7[None, :] + beta * V7 * s[:, None]
    c9e = gi9 * c9[None, :]
    D_tot = b0 + blk['F6'] * c6e + blk['F7'] * c7e + blk['F9'] * c9e
    y = sensor_vec(D_tot)
    return (1 - FC[None, :]) * y + FC[None, :] * CR

def residuals(th):
    res = []
    for blk in BLOCKS:
        g = grid_theta(blk, th)
        res.append((g - blk['obs'])[blk['msk']])
    return np.concatenate(res)

def pooled_r2(th):
    pred, obs = [], []
    for blk in BLOCKS:
        g = grid_theta(blk, th)
        pred.append(g[blk['msk']]); obs.append(blk['obs'][blk['msk']])
    pred, obs = np.concatenate(pred), np.concatenate(obs)
    r2 = 1 - np.sum((obs - pred) ** 2) / np.sum((obs - obs.mean()) ** 2)
    rms = float(np.sqrt(np.mean((obs - pred) ** 2)))
    return obs.size, r2, rms

# ---- fit -------------------------------------------------------------------
n0, r2_0, rms0 = pooled_r2(THETA0)
print(f'COLD (locked-from-singles)  n={n0}  R2={r2_0:.4f}  RMS={rms0:.4f}')

sol = least_squares(residuals, THETA0, bounds=(LO, HI), method='trf',
                    x_scale='jac', max_nfev=4000)
THETA = sol.x
n1, r2_1, rms1 = pooled_r2(THETA)
print(f'WARM (fit on all heatmaps)  n={n1}  R2={r2_1:.4f}  RMS={rms1:.4f}')
print('\nfitted parameters:')
for nm, a, b in zip(PNAMES, THETA0, THETA):
    print(f'  {nm:5s}  {a:10.4f}  ->  {b:10.4f}')

with open(BUNDLE / 'data' / 'combo_warmfit_params.json', 'w') as f:
    json.dump({'free_params': dict(zip(PNAMES, THETA.tolist())),
               'start_locked': dict(zip(PNAMES, THETA0.tolist())),
               'cold': {'n': n0, 'r2': r2_0, 'rms': rms0},
               'warm': {'n': n1, 'r2': r2_1, 'rms': rms1},
               'note': 'AC-layer warm fit on all 8 combo heatmaps; '
                       'receptor binding + sensor + gamma fixed.'}, f, indent=2)

# ---- parity scatter of the warm fit ----------------------------------------
COL = {'WT (siNT)': '#d62728'}
for k, c in zip(ORDER[1:], cm.get_cmap('viridis')(np.linspace(0, 1, 7))):
    COL[k] = c

series = {c: ([], []) for c in ORDER}
for blk in BLOCKS:
    cond = ORDER[blk['ci']]
    g = grid_theta(blk, THETA)
    series[cond][0].append(g[blk['msk']])
    series[cond][1].append(blk['obs'][blk['msk']])

fig, ax = plt.subplots(figsize=(6.2, 6.5))
LOx, HIx = -0.05, 1.08
ax.plot([LOx, HIx], [LOx, HIx], color='#333333', lw=1.1, zorder=1)
ax.grid(True, color='#e8e8e8', lw=0.6, zorder=0)
ax.set_axisbelow(True)
for cond in ORDER:
    P = np.concatenate(series[cond][0]); O = np.concatenate(series[cond][1])
    ax.scatter(P, O, s=22, color=COL[cond], alpha=0.55, linewidths=0,
               zorder=3, rasterized=True)
ax.set_xlim(LOx, HIx); ax.set_ylim(LOx, HIx); ax.set_aspect('equal')
ax.set_xlabel('Model prediction  (cAMP, norm.)')
ax.set_ylabel('Measured cAMP  (norm.)')
ax.set_title('Model fitted to all 8 combo heatmaps', pad=10)
ax.text(0.035, 0.975,
        f'fit on heatmaps   n = {n1}    R$^2$ = {r2_1:.3f}    RMS = {rms1:.3f}',
        transform=ax.transAxes, va='top', ha='left', fontsize=10,
        bbox=dict(boxstyle='round,pad=0.45', fc='white', ec='#999999', lw=0.8))
handles = [Line2D([0], [0], marker='o', linestyle='', markersize=7.5,
                  markerfacecolor=COL[c], markeredgecolor='none', label=c)
           for c in ORDER]
leg = ax.legend(handles=handles, loc='lower right', fontsize=8.7,
                frameon=True, handletextpad=0.3, borderpad=0.5,
                labelspacing=0.32)
leg.get_frame().set_edgecolor('#cccccc'); leg.get_frame().set_linewidth(0.8)

out = BUNDLE / 'panel_e_parity_scatter_fitted'
fig.savefig(f'{out}.png', dpi=200)
fig.savefig(f'{out}.svg', dpi=150)
print(f'\n-> {out}.png / .svg')
