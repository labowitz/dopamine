#!/usr/bin/env python3
"""
Plot 2 — eMSN response with vs without AC2, at two DRD2/DRD1 ratios:
balanced (1.0) and DRD2-dominant (1.5).

Normalization: shared dMSN/iMSN reference (dMSN max = +1, iMSN min = -1).
eMSN traces sit between, with the AC2 effect visible as amplitude collapse.

F values (dorsal-striatum CPM-scaled, no AC1):
  eMSN natural:  AC2 0.047, AC5 0.634, AC9 0.128
  eMSN ΔAC2:     AC2 0.010 (dMSN-level), AC5 0.634, AC9 0.128
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'

sys.path.insert(0, str(HERE))
import figure_style as fs
fs.apply_style()

# ---------- Load CHO biochemistry ----------------------------------------

def _val(p):
    if isinstance(p, dict) and 'value' in p:
        return float(p['value'])
    return float(p)

with open(DATA / 'phase_d6_results.json') as f: D6 = json.load(f)
P = D6['params']
B0 = P['b0']
B6, B7, B9 = P['b6'], P['b7'], P['b9']
V6, V7, V9 = P['Vmax6'], P['Vmax7'], P['Vmax9']
K6, K7, K9 = P['Km6'], P['Km7'], P['Km9']
M6, M7, M9 = P['m6'], P['m7'], P['m9']
K_SENS = P['K_sens']

with open(DATA / 'sensor_camping1_FSK.json') as f: SENS = json.load(f)
Y_MAX, N_SENS = SENS['y_max'], SENS['n_sens']

with open(DATA / 'Fig2c_DRD1_params.json') as f: PD1 = json.load(f)['baseline']['params']
KD_DRD1   = _val(PD1['Kd']); NR_DRD1 = _val(PD1['n']); RHO0_DRD1 = _val(PD1['rho0'])

with open(DATA / 'Fig2c_DRD2_params.json') as f: PD2 = json.load(f)['baseline']['params']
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
with open(DATA / 'panel_d_gi_results_gammaLocked.json') as f: GIFIT = json.load(f)
EPS6 = GIFIT['free_params']['eps6']
EPS7 = GIFIT['free_params']['eps7']
EPS9 = GIFIT['free_params']['eps9']

AC_BIOCHEM = {
    'AC2': {'V': V7, 'K': K7, 'm': M7, 'eps': EPS7, 'b': B7},
    'AC5': {'V': V6, 'K': K6, 'm': M6, 'eps': EPS6, 'b': B6},
    'AC9': {'V': V9, 'K': K9, 'm': M9, 'eps': EPS9, 'b': B9},
}
APC_BG, ALPHA_SNAP = 297.0, 3.48

def hill(x, K, m):
    if x <= 0 or K <= 0: return 0.0
    return x ** m / (x ** m + K ** m)

def rho(L, Kd, n, rho0):
    if L <= 0: return rho0
    return rho0 + (1 - rho0) * L ** n / (L ** n + Kd ** n)

def sensor(D):
    if D <= 0: return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_cAMP(DA, tau_drd1, tau_drd2, F_dict):
    rho_drd1 = rho(DA, KD_DRD1, NR_DRD1, RHO0_DRD1)
    rho_drd2 = rho(DA, KD_DRD2, NR_DRD2, RHO0_DRD2)
    D_Gs = tau_drd1 * rho_drd1
    D_Gi = tau_drd2 * rho_drd2
    sgi = hill(D_Gi, KM_DRD2, M_DRD2)
    D_tot = B0
    for name, F in F_dict.items():
        if F <= 0: continue
        p = AC_BIOCHEM[name]
        c   = p['b'] + p['V'] * hill(D_Gs, p['K'], p['m'])
        c_e = c * max(1 - p['eps'] * sgi, 0.0)
        D_tot += F * c_e
    return sensor(D_tot)

# ---------- F profiles (dorsal striatum) ---------------------------------

F_dMSN_natural = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.182}
F_iMSN_natural = {'AC2': 0.004, 'AC5': 0.634, 'AC9': 0.173}
F_eMSN_natural = {'AC2': 0.047, 'AC5': 0.634, 'AC9': 0.128}
F_eMSN_dAC2    = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.128}    # dMSN-level AC2

# ---------- Receptor taus -----------------------------------------------

TAU_DRD1 = 1500.0  # higher absolute level so Gi tone saturates AC5 at ratio~1
TAU_DRD2_iMSN = max((TAU_DRD1 - APC_BG) * ALPHA_SNAP, 0.0)

DA = np.logspace(-10, -3, 400)

def curve(F, tau_d1, tau_d2):
    return np.array([predict_cAMP(da, tau_d1, tau_d2, F) for da in DA])

# References (define ±1)
ref_dMSN = curve(F_dMSN_natural, TAU_DRD1, 0.0)
ref_iMSN = curve(F_iMSN_natural, 0.0, TAU_DRD2_iMSN)

POS_NORM = max(ref_dMSN.max() - ref_dMSN[0], 1e-9)
NEG_NORM = max(ref_iMSN[0] - ref_iMSN.min(), 1e-9)

def normalize_shared(y):
    """Subtract own baseline; divide positive deviations by dMSN range,
    negative by iMSN range. eMSN curves sit between ±1 per their dynamic range."""
    base = y[0]
    d = y - base
    return np.where(d >= 0, d / POS_NORM, d / NEG_NORM)

# ---------- eMSN traces -------------------------------------------------

def tau_d2(ratio):
    return max((ratio * TAU_DRD1 - APC_BG) * ALPHA_SNAP, 0.0)

y_eMSN_bal_nat  = curve(F_eMSN_natural, TAU_DRD1, tau_d2(1.0))
y_eMSN_bal_dAC2 = curve(F_eMSN_dAC2,    TAU_DRD1, tau_d2(1.0))
y_eMSN_15_nat   = curve(F_eMSN_natural, TAU_DRD1, tau_d2(1.3))
y_eMSN_15_dAC2  = curve(F_eMSN_dAC2,    TAU_DRD1, tau_d2(1.3))

# ---------- Plot ---------------------------------------------------------

fig, ax = plt.subplots(figsize=(fs.cm_to_inch(8.5), fs.cm_to_inch(6.5)))

TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)

# Reference traces (thin, for orientation)
ax.semilogx(DA, normalize_shared(ref_dMSN),
            color=fs.COLOR_GS, lw=fs.LINE_WIDTH, alpha=0.45,
            label='dMSN', zorder=2)
ax.semilogx(DA, normalize_shared(ref_iMSN),
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH, alpha=0.45,
            label='iMSN', zorder=2)

# eMSN balanced (DRD2/DRD1 = 1.0) — red
COLOR_BAL = '#d62728'
ax.semilogx(DA, normalize_shared(y_eMSN_bal_nat),
            color=COLOR_BAL, lw=fs.LINE_WIDTH_THICK, alpha=0.55,
            label='eMSN balanced', zorder=3)
ax.semilogx(DA, normalize_shared(y_eMSN_bal_dAC2),
            color=COLOR_BAL, lw=fs.LINE_WIDTH_THICK, linestyle='--',
            label='eMSN balanced, ΔAC2', zorder=4)

# eMSN DRD2-dominant (1.5) — purple
COLOR_15 = '#6a4c93'
ax.semilogx(DA, normalize_shared(y_eMSN_15_nat),
            color=COLOR_15, lw=fs.LINE_WIDTH_THICK, alpha=0.55,
            label='eMSN DRD2/DRD1 = 1.3', zorder=3)
ax.semilogx(DA, normalize_shared(y_eMSN_15_dAC2),
            color=COLOR_15, lw=fs.LINE_WIDTH_THICK, linestyle='--',
            label='eMSN DRD2/DRD1 = 1.3, ΔAC2', zorder=4)

ax.set_xlim(1e-10, 1e-3)
ax.set_ylim(-1.15, 1.15)
xticks = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
xtick_labels = ['0', r'$10^{-9}$', r'$10^{-8}$', r'$10^{-7}$',
                r'$10^{-6}$', r'$10^{-5}$', r'$10^{-4}$', r'$10^{-3}$']
ax.xaxis.set_major_locator(FixedLocator(xticks))
ax.xaxis.set_major_formatter(FixedFormatter(xtick_labels))
ax.xaxis.set_minor_locator(FixedLocator([]))
ax.tick_params(direction='in', which='both')
ax.set_xlabel('[Dopamine] (M)')
ax.set_ylabel('Normalized cAMP')
ax.legend(loc='lower right', fontsize=fs.FONT_SIZE - 1, frameon=False,
          borderpad=0.3, handlelength=1.5)

fig.tight_layout()
OUT = HERE / 'plot2_eMSN'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg}}')

print('\n--- Saturating amplitudes (normalized) ---')
for name, y in [('dMSN ref', ref_dMSN), ('iMSN ref', ref_iMSN),
                ('eMSN balanced (AC2+)', y_eMSN_bal_nat),
                ('eMSN balanced (ΔAC2)', y_eMSN_bal_dAC2),
                ('eMSN 1.3 (AC2+)', y_eMSN_15_nat),
                ('eMSN 1.3 (ΔAC2)', y_eMSN_15_dAC2)]:
    yn = normalize_shared(y)
    print(f'  {name:25s}  sat={yn[-1]:+.3f}')
