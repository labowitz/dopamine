#!/usr/bin/env python3
"""
AC-repertoire scan: enumerate all 2^4 = 16 binary present/absent compositions
of {AC1, AC2, AC5, AC9} and, within each, sweep a 3x3 receptor grid
(DRD1 x DRD2 ∈ {0, 1000, 3000}) under dopamine doses spanning 10⁻¹⁰ to 10⁻³ M.

Goal: visually inventory the qualitative dose-response repertoire that the
operational model produces across the discrete AC simplex. Each panel shows
9 overlaid dose-response curves; 16 panels arranged on a 4x4 grid where
rows = (AC1, AC2) state and columns = (AC5, AC9) state.

AC parameter assignments (model machinery identical to panel_E_combo_predict):
  - AC2 = CHO AC7 (V7, K7, m7, ε7) — Gβγ-attenuated (small ε), the eMSN amplifier
  - AC5 = CHO AC6 (V6, K6, m6, ε6) — canonical Gαs↑ / Gαi↓
  - AC9 = CHO AC9 (V9, K9, m9, ε9)
  - AC1 = LITERATURE DEFAULT (Gαs-stimulated, Gβγ-INHIBITED; not in CHO data).
          V₁ = V_AC5, K₁ = K_AC5, m₁ = m_AC5, ε₁ = 1.0.
          ε₁ is the key parameter to sweep later if AC1 behavior looks interesting.

Outputs:
  scan_ac_repertoire.{png,svg,pdf}   — 4x4 panel figure
  scan_curves.csv                    — long-format CSV of every curve (for searches)
"""
from __future__ import annotations
import json, sys, csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'

sys.path.insert(0, str(HERE))
import figure_style as fs
fs.apply_style()

# ---------- LOAD LOCKED PARAMETERS ------------------------------------------

def _val(p):
    if isinstance(p, dict) and 'value' in p:
        return float(p['value'])
    return float(p)

with open(DATA / 'phase_d6_results.json') as f:
    D6 = json.load(f)
P = D6['params']
B0 = P['b0']
B6, B7, B9 = P['b6'], P['b7'], P['b9']
V6, V7, V9 = P['Vmax6'], P['Vmax7'], P['Vmax9']
K6, K7, K9 = P['Km6'], P['Km7'], P['Km9']
M6, M7, M9 = P['m6'], P['m7'], P['m9']
K_SENS = P['K_sens']

with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
Y_MAX, N_SENS = SENS['y_max'], SENS['n_sens']

with open(DATA / 'Fig2c_DRD1_params.json') as f:
    PD1 = json.load(f)['baseline']['params']
KD_DRD1   = _val(PD1['Kd']); NR_DRD1 = _val(PD1['n']); RHO0_DRD1 = _val(PD1['rho0'])

with open(DATA / 'Fig2c_DRD2_params.json') as f:
    PD2 = json.load(f)['baseline']['params']
KD_DRD2   = _val(PD2['Kd']); NR_DRD2 = _val(PD2['n']); RHO0_DRD2 = _val(PD2['rho0'])
KM_DRD2   = _val(PD2['Km']); M_DRD2  = _val(PD2['m'])

# PROVENANCE NOTE (added 30 Nov 2026, behaviour deliberately unchanged).
# This loads the 3-eps fit (eps6 1.0896, eps7 0.5500, eps9 1.4032). Supplementary
# Table 11 describes eps9 as fixed at zero for Figures 5F and 6; the published
# figures were in fact produced with the values in this file. Re-running with
# eps9 = 0 changes Figure 5F's R2 from 0.881 to 0.884 and shifts the eMSN
# plateaus in Figure 6 panels D and E; panel C is unchanged and no qualitative
# feature moves. Left as published so this code reproduces the figures exactly.
# See PARAMETER_PROVENANCE.md.
with open(DATA / 'panel_d_gi_results_gammaLocked.json') as f:
    GIFIT = json.load(f)
EPS6 = GIFIT['free_params']['eps6']
EPS7 = GIFIT['free_params']['eps7']
EPS9 = GIFIT['free_params']['eps9']

# ---------- AC PARAMETER TABLE (model AC name → params) ---------------------
# Striatal naming: AC1 (Gβγ inhibited), AC2 (Gβγ potentiated),
# AC5 (Gαs+/Gαi-), AC9 (weak Gs).
AC_PARAMS = {
    'AC1': {'V': V6,  'K': K6,  'm': M6,  'eps': 1.00, 'b': 0.0},  # literature default
    'AC2': {'V': V7,  'K': K7,  'm': M7,  'eps': EPS7, 'b': B7},   # CHO AC7
    'AC5': {'V': V6,  'K': K6,  'm': M6,  'eps': EPS6, 'b': B6},   # CHO AC6
    'AC9': {'V': V9,  'K': K9,  'm': M9,  'eps': EPS9, 'b': B9},   # CHO AC9
}
AC_ORDER = ['AC1', 'AC2', 'AC5', 'AC9']

# ---------- MODEL -----------------------------------------------------------

def hill(x, K, m):
    if x <= 0 or K <= 0:
        return 0.0
    return x ** m / (x ** m + K ** m)

def rho(DA, Kd, n, rho0):
    if DA <= 0:
        return rho0
    return rho0 + (1 - rho0) * DA ** n / (DA ** n + Kd ** n)

def s_gi(DA, tau_drd2):
    r = rho(DA, KD_DRD2, NR_DRD2, RHO0_DRD2)
    D = max(tau_drd2, 0.0) * r
    return hill(D, KM_DRD2, M_DRD2)

def sensor(D):
    if D <= 0:
        return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_cAMP_general(DA, tau_drd1, tau_drd2, ac_mask):
    """ac_mask: dict name->bool. Active ACs each contribute c_iᵉ with weight 1."""
    rho_gs = rho(DA, KD_DRD1, NR_DRD1, RHO0_DRD1)
    D_Gs = tau_drd1 * rho_gs
    sgi = s_gi(DA, tau_drd2)
    D_tot = B0
    for name in AC_ORDER:
        if not ac_mask.get(name, False):
            continue
        p = AC_PARAMS[name]
        c = p['b'] + p['V'] * hill(D_Gs, p['K'], p['m'])
        c_e = c * max(1 - p['eps'] * sgi, 0.0)
        D_tot += c_e
    return sensor(D_tot)

# ---------- SCAN SETUP ------------------------------------------------------

DRD1_VALS = [0, 1000, 3000]
DRD2_VALS = [0, 1000, 3000]
APC_BG, ALPHA_SNAP = 297.0, 3.48

def tau_drd2_from_apc(apc_units):
    return max((apc_units - APC_BG) * ALPHA_SNAP, 0.0)

DA = np.logspace(-10, -3, 50)

# Receptor combos & colors. Color = DRD2 level (orange→purple→blue),
# linestyle = DRD1 level (dotted → dashed → solid).
RECEPTOR_COMBOS = [
    (d1, d2) for d2 in DRD2_VALS for d1 in DRD1_VALS
]
DRD2_COLOR = {0: '#E8792B', 1000: '#7E4FBF', 3000: '#2E75B6'}  # orange → purple → blue
DRD1_STYLE = {0: ':', 1000: '--', 3000: '-'}

# ---------- ENUMERATE 16 AC COMPOSITIONS ------------------------------------

# bit 0 = AC9, bit 1 = AC5, bit 2 = AC2, bit 3 = AC1
def comp_from_idx(idx):
    return {
        'AC9': bool(idx & 0b0001),
        'AC5': bool(idx & 0b0010),
        'AC2': bool(idx & 0b0100),
        'AC1': bool(idx & 0b1000),
    }

def title_for(mask):
    active = [n for n in AC_ORDER if mask[n]]
    if not active:
        return 'no AC'
    return ' + '.join(active)

# ---------- RUN THE SCAN ---------------------------------------------------

curves = {}  # (comp_idx, d1, d2) → cAMP array
for comp_idx in range(16):
    mask = comp_from_idx(comp_idx)
    for d1 in DRD1_VALS:
        for d2 in DRD2_VALS:
            tau2 = tau_drd2_from_apc(d2)
            y = np.array([
                predict_cAMP_general(da, d1, tau2, mask) for da in DA
            ])
            curves[(comp_idx, d1, d2)] = y

# ---------- CSV DUMP -------------------------------------------------------

with open(HERE / 'scan_curves.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow([
        'comp_idx', 'AC1', 'AC2', 'AC5', 'AC9',
        'composition_label',
        'DRD1', 'DRD2', 'DA_M', 'cAMP',
    ])
    for comp_idx in range(16):
        mask = comp_from_idx(comp_idx)
        label = title_for(mask)
        for d1 in DRD1_VALS:
            for d2 in DRD2_VALS:
                y = curves[(comp_idx, d1, d2)]
                for da, val in zip(DA, y):
                    w.writerow([
                        comp_idx,
                        int(mask['AC1']), int(mask['AC2']),
                        int(mask['AC5']), int(mask['AC9']),
                        label, d1, d2, da, val,
                    ])
print(f'Saved CSV: {HERE / "scan_curves.csv"}')

# ---------- FIGURE ---------------------------------------------------------

# 4x4 layout:
#   rows: (AC1, AC2) state — 00, 01, 10, 11
#   cols: (AC5, AC9) state — 00, 01, 10, 11
# but our bit encoding is (AC1<<3) | (AC2<<2) | (AC5<<1) | AC9.
# So composition_index = (row_idx >> 0 maps to AC1+AC2 high bits, col_idx to AC5+AC9 low bits).
def grid_position(idx):
    """Return (row, col) for panel of given comp_idx, so rows = AC1/AC2 state."""
    ac1 = (idx >> 3) & 1
    ac2 = (idx >> 2) & 1
    ac5 = (idx >> 1) & 1
    ac9 = idx & 1
    row = (ac1 << 1) | ac2
    col = (ac5 << 1) | ac9
    return row, col

# Build figure: 4x4 panels, decent size for 9 curves each
fig, axes = plt.subplots(
    4, 4,
    figsize=(fs.cm_to_inch(20), fs.cm_to_inch(20)),
    sharex=True, sharey=True,
)

# Light tints
TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.04)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.06)

# Plot each composition
for comp_idx in range(16):
    row, col = grid_position(comp_idx)
    ax = axes[row, col]
    mask = comp_from_idx(comp_idx)

    ax.axhspan(0, 1, facecolor=TINT_GS, zorder=0)

    for d1 in DRD1_VALS:
        for d2 in DRD2_VALS:
            y = curves[(comp_idx, d1, d2)]
            ax.semilogx(DA, y,
                        color=DRD2_COLOR[d2],
                        linestyle=DRD1_STYLE[d1],
                        lw=fs.LINE_WIDTH, alpha=0.85, zorder=3)
    ax.set_title(title_for(mask), fontsize=fs.FONT_SIZE)
    ax.set_xlim(1e-10, 1e-3)
    ax.set_ylim(-0.02, 1.0)
    xticks = [1e-10, 1e-8, 1e-6, 1e-4]
    xtick_labels = ['0', r'$10^{-8}$', r'$10^{-6}$', r'$10^{-4}$']
    ax.xaxis.set_major_locator(FixedLocator(xticks))
    ax.xaxis.set_major_formatter(FixedFormatter(xtick_labels))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.tick_params(direction='in', which='both', labelsize=fs.FONT_SIZE - 1)
    if col == 0:
        ax.set_ylabel('cAMP signal', fontsize=fs.FONT_SIZE)
    if row == 3:
        ax.set_xlabel('Dopamine (M)', fontsize=fs.FONT_SIZE)

# Legend in one panel
legend_handles = []
for d2 in DRD2_VALS:
    for d1 in DRD1_VALS:
        legend_handles.append(plt.Line2D(
            [0], [0],
            color=DRD2_COLOR[d2], linestyle=DRD1_STYLE[d1], lw=fs.LINE_WIDTH,
            label=f'DRD1={d1}, DRD2={d2}',
        ))

# Place legend below the grid
fig.legend(handles=legend_handles,
           loc='lower center', ncol=3, frameon=False,
           fontsize=fs.FONT_SIZE - 1,
           bbox_to_anchor=(0.5, -0.02))

fig.suptitle(
    'AC-repertoire scan — 16 compositions × 9 receptor combinations\n'
    'rows: (AC1, AC2) state  •  columns: (AC5, AC9) state\n'
    'color: DRD2 level (orange/purple/blue = 0/1000/3000)  •  linestyle: DRD1 level (dotted/dashed/solid = 0/1000/3000)',
    fontsize=fs.FONT_SIZE + 0.5, y=1.01,
)
fig.tight_layout()

OUT = HERE / 'scan_ac_repertoire'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
fig.savefig(f'{OUT}.pdf', bbox_inches='tight')
print(f'Saved figure: {OUT}.{{png,svg,pdf}}')

# Summary metrics for terminal
print('\n--- Saturating cAMP per composition (DRD1=3000, DRD2=0 / dMSN-like) ---')
for comp_idx in range(16):
    mask = comp_from_idx(comp_idx)
    sat = curves[(comp_idx, 3000, 0)][-1]
    sup = curves[(comp_idx, 3000, 3000)][-1]
    label = title_for(mask)
    print(f'  [{comp_idx:2d}]  {label:32s}  dMSN-sat={sat:.3f}  eMSN-sat(d2=3k)={sup:.3f}')
