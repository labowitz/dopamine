#!/usr/bin/env python3
"""
Plot 3 — Co-transmission (dopamine + adenosine).

Same conventions as Plot 2:
  - References (faint): dMSN (no Ado, no FSK) and iMSN FSK-pretreated
    (shifted so FSK max = 0, drops to -1)
  - Focal traces (bold): dMSN + Ado, iMSN + Ado, eMSN + Ado ± AC2
    (no forskolin on focal traces — adenosine provides Gs drive for iMSN)

Per-trace baseline subtraction, normalized by shared dMSN range (POS_NORM)
and shared iMSN FSK range (NEG_NORM).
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

KD_A2A = 150e-9; N_A2A = 1.0; RHO0_A2A = 0.005
KD_A1  = 10e-9;  N_A1  = 1.0; RHO0_A1  = 0.005

def hill(x, K, m):
    if x <= 0 or K <= 0: return 0.0
    return x ** m / (x ** m + K ** m)

def rho(L, Kd, n, rho0):
    if L <= 0: return rho0
    return rho0 + (1 - rho0) * L ** n / (L ** n + Kd ** n)

def sensor(D):
    if D <= 0: return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_cAMP(DA, Ado, tau_drd1, tau_drd2, tau_A1, tau_A2A, F_dict, forskolin=False):
    rho_drd1 = rho(DA,  KD_DRD1, NR_DRD1, RHO0_DRD1)
    rho_drd2 = rho(DA,  KD_DRD2, NR_DRD2, RHO0_DRD2)
    rho_A1   = rho(Ado, KD_A1,   N_A1,    RHO0_A1)
    rho_A2A  = rho(Ado, KD_A2A,  N_A2A,   RHO0_A2A)
    D_Gs = tau_drd1 * rho_drd1 + tau_A2A * rho_A2A
    D_Gi = tau_drd2 * rho_drd2 + tau_A1  * rho_A1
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

# ---------- F profiles -------------------------------------------------

F_dMSN_natural = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.182}
F_iMSN_natural = {'AC2': 0.000, 'AC5': 0.634, 'AC9': 0.173}  # iMSN ≈ no AC2
F_eMSN_natural = {'AC2': 0.047, 'AC5': 0.634, 'AC9': 0.128}
F_eMSN_dAC2    = {**F_eMSN_natural, 'AC2': 0.010}            # dMSN-level AC2

# ---------- Receptor taus ----------------------------------------------

TAU_DRD1 = 5000.0
TAU_DRD2 = max((TAU_DRD1 - APC_BG) * ALPHA_SNAP, 0.0)
TAU_A2A_iMSN = 1500.0
TAU_A1_all   = max((1000.0 - APC_BG) * ALPHA_SNAP, 0.0)  # ADORA1 in all MSNs (~similar CPM)

ADO_NONE       = 0.0
ADO_SATURATING = 1e-5
DA = np.logspace(-10, -3, 400)

def curve(F, tau_drd1, tau_drd2, tau_A1, tau_A2A, Ado, forskolin=False):
    return np.array([
        predict_cAMP(da, Ado, tau_drd1, tau_drd2, tau_A1, tau_A2A, F, forskolin=forskolin)
        for da in DA
    ])

# ---------- References ------------------------------------------------

ref_dMSN = curve(F_dMSN_natural, TAU_DRD1, 0.0, 0.0, 0.0, ADO_NONE)
ref_iMSN_FSK = curve(F_iMSN_natural, 0.0, TAU_DRD2, 0.0, 0.0, ADO_NONE, forskolin=True)

POS_NORM = max(ref_dMSN.max() - ref_dMSN[0], 1e-9)
NEG_NORM = max(ref_iMSN_FSK[0] - ref_iMSN_FSK.min(), 1e-9)

def normalize_shared(y):
    """Per-trace baseline subtraction, shared pos/neg norms."""
    base = y[0]
    d = y - base
    return np.where(d >= 0, d / POS_NORM, d / NEG_NORM)

# ---------- Focal traces --------------------------------------------

# dMSN + adenosine (no FSK, A1 adds Gi tone)
y_dMSN_ado = curve(F_dMSN_natural, TAU_DRD1, 0.0, TAU_A1_all, 0.0, ADO_SATURATING)
# iMSN + adenosine (no FSK, A2A drives Gs, A1+DRD2 drive Gi)
y_iMSN_ado = curve(F_iMSN_natural, 0.0, TAU_DRD2, TAU_A1_all, TAU_A2A_iMSN, ADO_SATURATING)
# eMSN + adenosine — both AC2+ and ΔAC2 variants
y_eMSN_ado_AC2  = curve(F_eMSN_natural, TAU_DRD1, TAU_DRD2, TAU_A1_all, 0.0, ADO_SATURATING)
y_eMSN_ado_dAC2 = curve(F_eMSN_dAC2,    TAU_DRD1, TAU_DRD2, TAU_A1_all, 0.0, ADO_SATURATING)

# ---------- Plot ---------------------------------------------------

fig, ax = plt.subplots(figsize=(fs.cm_to_inch(9.5), fs.cm_to_inch(6.5)))

TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)

# Faint references
ax.semilogx(DA, normalize_shared(ref_dMSN), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='dMSN', zorder=2)
ax.semilogx(DA, normalize_shared(ref_iMSN_FSK), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='iMSN (FSK)', zorder=2)

# Focal: dMSN + Ado, iMSN + Ado, eMSN + Ado (AC2+ / ΔAC2)
ax.semilogx(DA, normalize_shared(y_dMSN_ado),
            color=fs.COLOR_GS, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
            label='dMSN + adenosine', zorder=5)
ax.semilogx(DA, normalize_shared(y_iMSN_ado),
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
            label='iMSN + adenosine', zorder=5)
COLOR_EMSN = '#7E4FBF'
ax.semilogx(DA, normalize_shared(y_eMSN_ado_AC2),
            color=COLOR_EMSN, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
            label='eMSN + adenosine', zorder=5)
ax.semilogx(DA, normalize_shared(y_eMSN_ado_dAC2),
            color=COLOR_EMSN, lw=fs.LINE_WIDTH_THICK + 0.3, linestyle='--',
            label='eMSN + adenosine ΔAC2', zorder=5)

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
ax.legend(loc='upper left', fontsize=fs.FONT_SIZE - 1, frameon=False,
          borderpad=0.3, handlelength=1.5)

fig.tight_layout()
OUT = HERE / 'plot3_cotransmission'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg}}')

print('\n--- Saturating amplitudes (normalized) ---')
for name, y in [
    ('dMSN ref', ref_dMSN),
    ('iMSN (FSK) ref', ref_iMSN_FSK),
    ('dMSN + ado', y_dMSN_ado),
    ('iMSN + ado', y_iMSN_ado),
    ('eMSN + ado (AC2+)', y_eMSN_ado_AC2),
    ('eMSN + ado (ΔAC2)', y_eMSN_ado_dAC2),
]:
    yn = normalize_shared(y)
    print(f'  {name:25s}  sat={yn[-1]:+.3f}')
