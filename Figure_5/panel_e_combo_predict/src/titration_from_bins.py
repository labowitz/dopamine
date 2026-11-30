#!/usr/bin/env python3
"""
Dopamine response of three cell types, from the panel-e combo model.

No forskolin. Each curve shows how one real cell type responds to a dopamine
titration, using the locked panel-e model (pe.predict_combo) and its locked
parameters / siAC fractions (pe.fractions_combo).

Three cell types, plotted in each of two AC backgrounds:
  * DRD1 only          - high DRD1, no DRD2.   Curve = DcAMP (Gs output).
  * DRD1 + DRD2        - high DRD1 (-2 bins), high DRD2.  Curve = DcAMP.
  * DRD2 only          - high DRD2, no DRD1.  A DRD1-null cell has no Gs
                         drive and essentially no cAMP output, so its
                         response is its Gi signalling drive: the model's
                         operational Gi term S(D) (pe.s_gi), shown negative.

Left  panel = WT          (AC6 + AC7 + AC9)
Right panel = AC6 + AC9   (AC7 knocked down)

All curves are referenced to no-dopamine, then each panel is normalized by
dividing all three curves by that panel's DRD1-only maximum (so DRD1-only
plateaus at 1). The DRD2 Gi-drive curve is capped at -1.

Presentation-styled: larger fonts, simplified legend, no guide annotations.

Output: panel_e_titration_from_bins.{png,svg} in the bundle root.
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import panel_E_combo_predict as pe   # loads locked params + applies style
import figure_style as fs

BUNDLE = HERE.parent

N_PE  = pe.N_PE
N_APC = pe.N_APC
TOP   = N_APC - 1

def tau1_of(j):
    return pe.PEA_C[j]

def tau2_of(i):
    return max((pe.APC_C[i] - pe.APC_BG) * pe.ALPHA_SNAP, 0.0)

# Receptor levels for the three cell types
TAU1_HI     = tau1_of(N_PE - 1)     # high DRD1   (DRD1-only cell)
TAU1_CORNER = tau1_of(N_PE - 3)     # DRD1 -2     (corner cell)
TAU2_HI     = tau2_of(TOP)          # high DRD2

DA_GRID = np.logspace(-11, -3, 200)

def dcamp(F, tau1, tau2):
    """DcAMP titration of a cell, straight from pe.predict_combo."""
    F6, F7, F9 = F
    base = pe.predict_combo(0.0, tau1, tau2, F6, F7, F9)
    return np.array([pe.predict_combo(DA, tau1, tau2, F6, F7, F9)
                     for DA in DA_GRID]) - base

def gi_drive(tau2):
    """DRD2 signalling drive: the model's operational Gi term S(D) = pe.s_gi,
    referenced to no-dopamine and shown negative (it is inhibitory)."""
    base = pe.s_gi(0.0, tau2)
    return -np.array([pe.s_gi(DA, tau2) - base for DA in DA_GRID])

# --- conditions (key for fractions_combo, display title) --------------------
PANELS = [
    ('WT (siNT)',       'WT'),
    ('AC6+AC9 (siAC7)', 'AC6 + AC9'),
]

gi = gi_drive(TAU2_HI)
print('Normalized endpoints (DRD1-only max = 1):')
for cond, title in PANELS:
    F = pe.fractions_combo(cond)
    o = dcamp(F, TAU1_HI, 0.0)
    p = dcamp(F, TAU1_CORNER, TAU2_HI)
    norm = o.max()
    b = np.clip(gi / norm, -1.0, None)
    print(f'  {title:<12s} DRD1-only={o[-1]/norm:+.3f}  '
          f'DRD1+DRD2={p[-1]/norm:+.3f}  DRD2-only={b[-1]:+.3f}')

# --- figure -----------------------------------------------------------------
# Presentation font sizes (override the 7pt paper style from figure_style)
PF_TITLE, PF_PANEL, PF_AXIS, PF_TICK, PF_LEG = 15, 14, 13, 12, 13

def main():
    W_CM, H_CM = 18.0, 8.2
    fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)),
                     constrained_layout=False)

    fig.text(0.5, 0.955, 'Dopamine response of three cell types',
             fontsize=PF_TITLE, fontweight='bold', ha='center', va='top')

    Y_LIM = (-1.13, 1.13)
    axes = [fig.add_axes([0.105, 0.190, 0.385, 0.585]),
            fig.add_axes([0.575, 0.190, 0.385, 0.585])]

    C_D1, C_COR, C_D2 = fs.COLOR_GS, fs.COLOR_ANTAGONISTIC, fs.COLOR_GI

    for ax, (cond, title) in zip(axes, PANELS):
        F = pe.fractions_combo(cond)

        # normalize all three curves by this panel's DRD1-only maximum
        o = dcamp(F, TAU1_HI, 0.0)
        norm = o.max()
        o_n = o / norm
        p_n = dcamp(F, TAU1_CORNER, TAU2_HI) / norm
        b_n = np.clip(gi / norm, -1.0, None)          # cap the Gi curve at -1

        ax.axhspan(Y_LIM[0], 0.0, color=fs.COLOR_GI, alpha=0.055, zorder=0)
        ax.axhline(0.0, color='#888', lw=1.0, zorder=2)

        ax.plot(DA_GRID, o_n, color=C_D1, lw=3.2, label='DRD1 only',
                zorder=4, solid_capstyle='round')
        ax.plot(DA_GRID, p_n, color=C_COR, lw=3.2, label='DRD1 + DRD2',
                zorder=4, solid_capstyle='round')
        ax.plot(DA_GRID, b_n, color=C_D2, lw=3.2, label='DRD2 only',
                zorder=3, solid_capstyle='round')

        ax.set_xscale('log')
        ax.set_xlim(DA_GRID[0], DA_GRID[-1])
        ax.set_ylim(*Y_LIM)
        ax.set_xticks([1e-11, 1e-9, 1e-7, 1e-5, 1e-3])
        ax.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
        ax.set_xlabel('Dopamine (M)', fontsize=PF_AXIS)
        ax.tick_params(labelsize=PF_TICK)
        ax.set_title(title, fontsize=PF_PANEL, color='#222', pad=8)

    axes[0].set_ylabel('Normalized response', fontsize=PF_AXIS)
    axes[1].tick_params(labelleft=False)
    axes[0].legend(fontsize=PF_LEG, loc='upper left', frameon=False,
                   handlelength=1.5, borderaxespad=0.5, labelspacing=0.45)

    out = BUNDLE / 'panel_e_titration_from_bins'
    fig.savefig(f'{out}.png', dpi=300)
    fig.savefig(f'{out}.svg')
    print(f'\n-> {out}.png / .svg')

if __name__ == '__main__':
    main()
