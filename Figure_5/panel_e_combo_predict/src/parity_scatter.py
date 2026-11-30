#!/usr/bin/env python3
"""
Measured vs predicted parity scatter for the panel-e cold combo prediction.

Pools every finite expression bin across all 8 siAC conditions and all 7
dopamine doses. The model prediction is the COLD forward prediction from
single-receptor fits (panel_E_combo_predict.predict_grid, no combo data in any
fit); the measurement is the gridded combo data (get_data). Every point is
plotted against the y = x identity line, coloured by siAC condition.

No low-DRD2 subset is highlighted - all points are plotted the same way.

Output: panel_e_parity_scatter.{png,svg} in the bundle root.
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import panel_E_combo_predict as pe   # locked panel-e model + all params
BUNDLE = HERE.parent

plt.rcParams.update({'font.size': 10.5, 'axes.titlesize': 12,
                     'axes.labelsize': 11.5, 'xtick.labelsize': 10,
                     'ytick.labelsize': 10, 'svg.fonttype': 'none'})

# legend / colour order (WT first, rest along viridis)
ORDER = ['WT (siNT)', 'AC6 only (siAC7+9)', 'AC7 only (siAC6+9)',
         'AC9 only (siAC6+7)', 'AC6+AC7 (siAC9)', 'AC6+AC9 (siAC7)',
         'AC7+AC9 (siAC6)', 'Triple KD (siAC6+7+9)']
COL = {'WT (siNT)': '#d62728'}
for k, c in zip(ORDER[1:], cm.get_cmap('viridis')(np.linspace(0, 1, 7))):
    COL[k] = c

# --- pool every finite (prediction, measurement) pair -----------------------
series = {}
for cond in ORDER:
    P, O = [], []
    for DA in pe.DOSES:
        pg = np.asarray(pe.predict_grid(cond, DA), float).ravel()
        og = np.asarray(pe.get_data(cond, DA), float).ravel()
        m = np.isfinite(pg) & np.isfinite(og)
        P.append(pg[m]); O.append(og[m])
    series[cond] = (np.concatenate(P), np.concatenate(O))
    print(f'  {cond:<24s} n={series[cond][0].size}')

allP = np.concatenate([series[c][0] for c in ORDER])
allO = np.concatenate([series[c][1] for c in ORDER])
n = allO.size
r2 = 1.0 - np.sum((allO - allP) ** 2) / np.sum((allO - allO.mean()) ** 2)
rms = float(np.sqrt(np.mean((allO - allP) ** 2)))
print(f'\nALL  n={n}  R2={r2:.3f}  RMS={rms:.3f}')

# --- figure -----------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6.2, 6.5))
LO, HI = -0.05, 1.08

ax.plot([LO, HI], [LO, HI], color='#333333', lw=1.1, zorder=1)
ax.grid(True, color='#e8e8e8', lw=0.6, zorder=0)
ax.set_axisbelow(True)

for cond in ORDER:
    P, O = series[cond]
    ax.scatter(P, O, s=22, color=COL[cond], alpha=0.55, linewidths=0,
               zorder=3, rasterized=True)

ax.set_xlim(LO, HI)
ax.set_ylim(LO, HI)
ax.set_aspect('equal')
ax.set_xlabel('Model prediction  (cAMP, norm.)')
ax.set_ylabel('Measured cAMP  (norm.)')
ax.set_title('All 8 conditions collapse onto y = x', pad=10)

ax.text(0.035, 0.975, f'all   n = {n}    R$^2$ = {r2:.3f}    RMS = {rms:.3f}',
        transform=ax.transAxes, va='top', ha='left', fontsize=10,
        bbox=dict(boxstyle='round,pad=0.45', fc='white', ec='#999999',
                  lw=0.8))

handles = [Line2D([0], [0], marker='o', linestyle='', markersize=7.5,
                  markerfacecolor=COL[c], markeredgecolor='none', label=c)
           for c in ORDER]
leg = ax.legend(handles=handles, loc='lower right', fontsize=8.7,
                frameon=True, handletextpad=0.3, borderpad=0.5,
                labelspacing=0.32)
leg.get_frame().set_edgecolor('#cccccc')
leg.get_frame().set_linewidth(0.8)

out = BUNDLE / 'panel_e_parity_scatter'
fig.savefig(f'{out}.png', dpi=200)
fig.savefig(f'{out}.svg', dpi=150)
print(f'-> {out}.png / .svg')

if __name__ == '__main__':
    pass
