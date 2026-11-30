#!/usr/bin/env python3
"""
compare_v2_v3.py — overlay panel d data between v2 (legacy upstream cache)
and v3 (per-plate-drift-corrected, fresh from DataGated_npy) for QC.

Renders a 2-row × 4-condition comparison:
  Row 1: raw Cit/KO at low PE-A bin (idx 3, PE-A ≈ 55) — left panel data
  Row 2: own-vehicle-normalized y_norm at high PE-A bin — right panel data
For each condition, v2 and v3 traces are overlaid with distinct colors.

Output:  panel_d_v2_vs_v3_compare.{png,svg}
"""
from __future__ import annotations
import sys, json
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DATA = BUNDLE / 'data'
sys.path.insert(0, str(HERE))
import figure_style as fs
fs.apply_style()

# Load both versions
v2_norm = np.load(DATA / 'panel_4b_drd2fsk.npz', allow_pickle=False)
v3_norm = np.load(DATA / 'panel_4b_drd2fsk_v3.npz', allow_pickle=False)
v2_raw  = np.load(DATA / 'panel_4b_drd2fsk_raw.npz', allow_pickle=False)
v3_raw  = np.load(DATA / 'panel_4b_drd2fsk_raw_v3.npz', allow_pickle=False)

CONDS = ['WT (siNT)', 'AC6+AC9 (siAC7)', 'AC9 only (siAC6+7)', 'Triple KD (siAC6+7+9)']
PEA_LOW_IDX = 3
PEA_HIGH_IDX = -1   # last bin (highest PE-A)

W_CM, H_CM = 18.0, 8.5
fig, axes = plt.subplots(2, 4, figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)),
                         constrained_layout=True)

for col, cond in enumerate(CONDS):
    # Top row: raw Cit/KO at low PE-A
    ax = axes[0, col]
    conc = v2_raw[f'{cond}__conc']
    z = list(conc).index(0.0)
    real_doses = np.asarray([c for c in conc if c > 0])
    pseudo_z = real_doses.min() / 10
    x = np.where(np.asarray(conc) > 0, conc, pseudo_z)
    ax.set_xscale('log')

    raw_v2 = v2_raw[f'{cond}__raw_medians'][:, PEA_LOW_IDX]
    raw_v3 = v3_raw[f'{cond}__raw_medians'][:, PEA_LOW_IDX]
    ax.plot(x, raw_v2, '-o', color='#888', ms=3, lw=0.8, label='v2 (legacy)')
    ax.plot(x, raw_v3, '-o', color='#d62728', ms=3, lw=0.8, label='v3 (per-plate)')
    ax.set_title(cond.split(' (')[0], fontsize=fs.FONT_SIZE, color=fs.COLOR_GI)
    ax.set_xlim(pseudo_z * 0.5, real_doses.max() * 3)
    ax.set_xticks([pseudo_z] + list(real_doses))
    ax.set_xticklabels(['0'] + [f'{int(np.floor(np.log10(c)))}' for c in real_doses],
                       fontsize=fs.FONT_SIZE - 1)
    ax.set_ylim(0, 22)
    if col == 0:
        ax.set_ylabel('Cit/KO @ low PE-A\n(unnormalized)', fontsize=fs.FONT_SIZE - 0.5)
        ax.legend(loc='lower right', fontsize=fs.FONT_SIZE - 1.5,
                  frameon=False, handlelength=1.2, handletextpad=0.3)
    ax.minorticks_off()

    # Bottom row: own-vehicle-normalized y_norm at high PE-A
    ax = axes[1, col]
    norm_v2 = v2_norm[f'{cond}__medians'][:, PEA_HIGH_IDX]
    norm_v3 = v3_norm[f'{cond}__medians'][:, PEA_HIGH_IDX]
    # Own-vehicle normalize each
    if norm_v2[z] > 0: norm_v2 = norm_v2 / norm_v2[z]
    if norm_v3[z] > 0: norm_v3 = norm_v3 / norm_v3[z]
    ax.plot(x, norm_v2, '-o', color='#888', ms=3, lw=0.8, label='v2 (legacy)')
    ax.plot(x, norm_v3, '-o', color='#d62728', ms=3, lw=0.8, label='v3 (per-plate)')
    ax.axhline(1.0, color='#aaa', lw=0.5, ls='--', zorder=1)
    ax.set_xscale('log')
    ax.set_xlim(pseudo_z * 0.5, real_doses.max() * 3)
    ax.set_xticks([pseudo_z] + list(real_doses))
    ax.set_xticklabels(['0'] + [f'{int(np.floor(np.log10(c)))}' for c in real_doses],
                       fontsize=fs.FONT_SIZE - 1)
    ax.set_ylim(0, 1.2)
    ax.set_xlabel('[DA] (log₁₀ M)', fontsize=fs.FONT_SIZE - 0.5)
    if col == 0:
        ax.set_ylabel('Normalized cAMP\n(high PE-A bin)', fontsize=fs.FONT_SIZE - 0.5)
    ax.minorticks_off()

out = BUNDLE / 'panel_d_v2_vs_v3_compare'
fig.savefig(f'{out}.png', dpi=600, bbox_inches='tight')
fig.savefig(f'{out}.svg', bbox_inches='tight')
print(f'→ {out}.png/.svg')
