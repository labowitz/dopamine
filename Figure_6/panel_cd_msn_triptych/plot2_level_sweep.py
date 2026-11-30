#!/usr/bin/env python3
"""
Plot 2 variant — eMSN response at three absolute receptor levels (DRD2/DRD1 = 1.0),
± AC2. Shows how AC2's buffering effect scales with absolute receptor abundance.

Normalization: shared dMSN/iMSN reference at the HIGHEST level (DRD1 = 2500),
so all eMSN traces sit within [-1, +1].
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

def predict_cAMP(DA, tau_drd1, tau_drd2, F_dict, forskolin=False):
    rho_drd1 = rho(DA, KD_DRD1, NR_DRD1, RHO0_DRD1)
    rho_drd2 = rho(DA, KD_DRD2, NR_DRD2, RHO0_DRD2)
    D_Gs = tau_drd1 * rho_drd1
    D_Gi = tau_drd2 * rho_drd2
    sgi = hill(D_Gi, KM_DRD2, M_DRD2)
    D_tot = B0
    for name, F in F_dict.items():
        if F <= 0: continue
        p = AC_BIOCHEM[name]
        gs_act = 1.0 if forskolin else hill(D_Gs, p['K'], p['m'])
        c   = p['b'] + p['V'] * gs_act
        c_e = c * max(1 - p['eps'] * sgi, 0.0)
        D_tot += F * c_e
    return sensor(D_tot)

F_dMSN_natural = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.182}
F_iMSN_natural = {'AC2': 0.004, 'AC5': 0.634, 'AC9': 0.173}
F_eMSN_natural = {'AC2': 0.047, 'AC5': 0.634, 'AC9': 0.128}
F_eMSN_dAC2    = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.128}

# Three absolute DRD1 levels, all at ratio = 1.0
LEVELS = [5000.0]
LEVEL_LABELS = ['']
LEVEL_COLORS = ['#7E4FBF']  # single eMSN color

# References at the highest level for normalization
TAU_REF = max(LEVELS)
TAU_DRD2_REF = max((TAU_REF - APC_BG) * ALPHA_SNAP, 0.0)  # panel-E convention

DA = np.logspace(-10, -3, 400)

def curve(F, tau_d1, tau_d2, forskolin=False):
    return np.array([predict_cAMP(da, tau_d1, tau_d2, F, forskolin=forskolin) for da in DA])

def tau_d2_of(level):
    return max((level - APC_BG) * ALPHA_SNAP, 0.0)  # panel-E APC→PE-A convention

ref_dMSN = curve(F_dMSN_natural, TAU_REF, 0.0)
ref_iMSN = curve(F_iMSN_natural, 0.0, TAU_DRD2_REF, forskolin=True)  # iMSN with FSK pretreatment
POS_NORM = max(ref_dMSN.max() - ref_dMSN[0], 1e-9)
NEG_NORM = max(ref_iMSN[0] - ref_iMSN.min(), 1e-9)  # absolute drop of FSK-iMSN

def normalize_shared(y):
    """Subtract own baseline; positive deviations / dMSN range, negative / iMSN range.
    dMSN saturates at +1, iMSN saturates at -1, eMSN sits between."""
    base = y[0]
    d = y - base
    return np.where(d >= 0, d / POS_NORM, d / NEG_NORM)

# ---------- Plot --------------------------------------------------------

fig, ax = plt.subplots(figsize=(fs.cm_to_inch(9.5), fs.cm_to_inch(6.5)))

TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)

# dMSN and iMSN reference traces (faded)
ax.semilogx(DA, normalize_shared(ref_dMSN), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='dMSN', zorder=2)
ax.semilogx(DA, normalize_shared(ref_iMSN), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='iMSN (FSK)', zorder=2)

# eMSN traces at each level, ± AC2
for level, label, color in zip(LEVELS, LEVEL_LABELS, LEVEL_COLORS):
    t2 = tau_d2_of(level)
    y_AC2 = curve(F_eMSN_natural, level, t2)
    y_dAC2 = curve(F_eMSN_dAC2,    level, t2)
    ax.semilogx(DA, normalize_shared(y_AC2),
                color=color, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
                label='eMSN (AC2+)', zorder=5)
    ax.semilogx(DA, normalize_shared(y_dAC2),
                color=color, lw=fs.LINE_WIDTH_THICK + 0.3, linestyle='--',
                label='eMSN ΔAC2', zorder=4)

ax.set_xlim(1e-10, 1e-3)
ax.set_ylim(-1.15, 1.15)
ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)
xticks = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
xtick_labels = ['0', r'$10^{-9}$', r'$10^{-8}$', r'$10^{-7}$',
                r'$10^{-6}$', r'$10^{-5}$', r'$10^{-4}$', r'$10^{-3}$']
ax.xaxis.set_major_locator(FixedLocator(xticks))
ax.xaxis.set_major_formatter(FixedFormatter(xtick_labels))
ax.xaxis.set_minor_locator(FixedLocator([]))
ax.tick_params(direction='in', which='both')
ax.set_xlabel('[Dopamine] (M)')
ax.set_ylabel('Normalized cAMP')
ax.legend(loc='upper left', fontsize=fs.FONT_SIZE - 2, frameon=False,
          borderpad=0.3, handlelength=1.5, ncol=2)

fig.tight_layout()
OUT = HERE / 'plot2_level_sweep'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg}}')

print('\n--- Saturating amplitudes ---')
for level, label in zip(LEVELS, LEVEL_LABELS):
    t2 = tau_d2_of(level)
    y_AC2  = normalize_shared(curve(F_eMSN_natural, level, t2))
    y_dAC2 = normalize_shared(curve(F_eMSN_dAC2,    level, t2))
    print(f'  DRD1={int(level):<5d}  AC2+ sat={y_AC2[-1]:+.3f}   ΔAC2 sat={y_dAC2[-1]:+.3f}')
