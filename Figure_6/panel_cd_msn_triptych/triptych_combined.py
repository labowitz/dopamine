#!/usr/bin/env python3
"""
Combined three-panel triptych: Plot 1 (D1 vs D2), Plot 2 (eMSN ± AC2),
Plot 3 (dopamine + adenosine cotransmission).

Width 13 cm total, shared y-axis (label on leftmost panel only).
Reuses computation from the individual plot1_unary.py, plot2_level_sweep.py,
and plot3_cotransmission.py scripts — keeps all model machinery consistent.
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

# ---------- Shared model machinery (identical across panels) -----------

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

def predict_cAMP_full(DA, Ado, tau_drd1, tau_drd2, tau_A1, tau_A2A, F_dict, forskolin=False):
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

F_dMSN_natural = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.182}
F_dMSN_plusAC2 = {**F_dMSN_natural, 'AC2': 0.047}
F_iMSN_natural = {'AC2': 0.004, 'AC5': 0.634, 'AC9': 0.173}
F_iMSN_plusAC2 = {**F_iMSN_natural, 'AC2': 0.047}
F_iMSN_zeroAC2 = {'AC2': 0.000, 'AC5': 0.634, 'AC9': 0.173}
F_eMSN_natural = {'AC2': 0.047, 'AC5': 0.634, 'AC9': 0.128}
F_eMSN_dAC2    = {**F_eMSN_natural, 'AC2': 0.010}

TAU_DRD1 = 5000.0
TAU_DRD2 = max((TAU_DRD1 - APC_BG) * ALPHA_SNAP, 0.0)
TAU_A2A_iMSN = 1500.0
TAU_A1_all   = 200.0  # ADORA1 ~25 CPM (~1/4 of ADORA2A ~100 CPM in iMSN);
                      # raw scaling, no 9.5× (A1 is a literature-added receptor,
                      # not a SNAP-DRD2-equivalent measurement channel).

ADO_NONE       = 0.0
ADO_SATURATING = 1e-5
DA = np.logspace(-10, -3, 400)

def curve(F, tau_drd1, tau_drd2, tau_A1, tau_A2A, Ado, forskolin=False):
    return np.array([
        predict_cAMP_full(da, Ado, tau_drd1, tau_drd2, tau_A1, tau_A2A, F, forskolin=forskolin)
        for da in DA
    ])

# ---------- Compute curves --------------------------------------------

# References (used by Plot 2 + Plot 3)
ref_dMSN     = curve(F_dMSN_natural, TAU_DRD1, 0.0, 0.0, 0.0, ADO_NONE)
ref_iMSN_FSK = curve(F_iMSN_zeroAC2, 0.0, TAU_DRD2, 0.0, 0.0, ADO_NONE, forskolin=True)
POS_NORM = max(ref_dMSN.max() - ref_dMSN[0], 1e-9)
NEG_NORM = max(ref_iMSN_FSK[0] - ref_iMSN_FSK.min(), 1e-9)

def normalize_p1(y):
    """Plot 1: per-trace normalization, dMSN-like → +1, iMSN-like → -1."""
    base = y[0]
    if y[-1] >= base:
        rng = max(y.max() - base, 1e-9)
    else:
        rng = max(base - y.min(), 1e-9)
    d = y - base
    return np.where(d >= 0, d / rng, d / rng)

def normalize_shared(y):
    """Plot 2: per-trace baseline, divide by shared POS_NORM / NEG_NORM."""
    base = y[0]
    d = y - base
    return np.where(d >= 0, d / POS_NORM, d / NEG_NORM)

def normalize_p3_focal(y):
    """Plot 3 focal (cotransmission): shared dMSN no-Ado baseline → reveals
    A2A baseline elevation in iMSN and A1 baseline suppression in dMSN."""
    shared_base = ref_dMSN[0]
    d = y - shared_base
    return np.where(d >= 0, d / POS_NORM, d / NEG_NORM)

# Plot 1 traces
y1_dMSN_nat = curve(F_dMSN_natural, TAU_DRD1, 0.0, 0.0, 0.0, ADO_NONE)
y1_dMSN_AC2 = curve(F_dMSN_plusAC2, TAU_DRD1, 0.0, 0.0, 0.0, ADO_NONE)
y1_iMSN_nat = curve(F_iMSN_natural, 0.0, TAU_DRD2, 0.0, 0.0, ADO_NONE)
y1_iMSN_AC2 = curve(F_iMSN_plusAC2, 0.0, TAU_DRD2, 0.0, 0.0, ADO_NONE)

# Plot 2 traces (DRD1=5000 single level, eMSN AC2+ and ΔAC2)
y2_eMSN_AC2  = curve(F_eMSN_natural, TAU_DRD1, TAU_DRD2, 0.0, 0.0, ADO_NONE)
y2_eMSN_dAC2 = curve(F_eMSN_dAC2,    TAU_DRD1, TAU_DRD2, 0.0, 0.0, ADO_NONE)

# Plot 3 traces (Cotransmission)
y3_dMSN_ado     = curve(F_dMSN_natural, TAU_DRD1, 0.0, TAU_A1_all, 0.0, ADO_SATURATING)
y3_iMSN_ado     = curve(F_iMSN_zeroAC2, 0.0, TAU_DRD2, TAU_A1_all, TAU_A2A_iMSN, ADO_SATURATING)
y3_eMSN_ado_AC2  = curve(F_eMSN_natural, TAU_DRD1, TAU_DRD2, TAU_A1_all, 0.0, ADO_SATURATING)
y3_eMSN_ado_dAC2 = curve(F_eMSN_dAC2,    TAU_DRD1, TAU_DRD2, TAU_A1_all, 0.0, ADO_SATURATING)

# ---------- Figure ----------------------------------------------------

fig, axes = plt.subplots(
    1, 3,
    figsize=(fs.cm_to_inch(13.0), fs.cm_to_inch(5.0)),
    sharey=True,
    gridspec_kw=dict(wspace=0.22),
)

TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

xticks = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
xtick_labels = ['0', r'$10^{-9}$', r'$10^{-8}$', r'$10^{-7}$',
                r'$10^{-6}$', r'$10^{-5}$', r'$10^{-4}$', r'$10^{-3}$']

def style_axis(ax, ylabel=False):
    ax.set_xlim(1e-10, 1e-3)
    ax.set_ylim(-1.15, 1.15)
    ax.xaxis.set_major_locator(FixedLocator(xticks))
    ax.xaxis.set_major_formatter(FixedFormatter(xtick_labels))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.tick_params(direction='in', which='both', labelsize=fs.FONT_SIZE - 2)
    ax.set_xlabel('[Dopamine] (M)', fontsize=fs.FONT_SIZE)
    if ylabel:
        ax.set_ylabel('Normalized cAMP', fontsize=fs.FONT_SIZE)

# ---- Panel 1: D1 vs D2 ± AC2 -----
ax = axes[0]
ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)
ax.semilogx(DA, normalize_p1(y1_dMSN_nat), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THICK, alpha=0.55, label='dMSN', zorder=3)
ax.semilogx(DA, normalize_p1(y1_dMSN_AC2), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THICK, linestyle='--', label='dMSN + AC2', zorder=4)
ax.semilogx(DA, normalize_p1(y1_iMSN_nat), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THICK, alpha=0.55, label='iMSN', zorder=3)
ax.semilogx(DA, normalize_p1(y1_iMSN_AC2), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THICK, linestyle='--', label='iMSN + AC2', zorder=4)
ax.legend(loc='center left', fontsize=fs.FONT_SIZE - 2, frameon=False,
          borderpad=0.2, handlelength=1.2)
ax.set_title('Single-receptor signaling', fontsize=fs.FONT_SIZE - 1)
style_axis(ax, ylabel=True)

# ---- Panel 2: eMSN ± AC2 -----
ax = axes[1]
ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)
ax.semilogx(DA, normalize_shared(ref_dMSN), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='dMSN', zorder=2)
ax.semilogx(DA, normalize_shared(ref_iMSN_FSK), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='iMSN (FSK)', zorder=2)
COLOR_EMSN = '#7E4FBF'
ax.semilogx(DA, normalize_shared(y2_eMSN_AC2),
            color=COLOR_EMSN, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
            label='eMSN (AC2+)', zorder=5)
ax.semilogx(DA, normalize_shared(y2_eMSN_dAC2),
            color=COLOR_EMSN, lw=fs.LINE_WIDTH_THICK + 0.3, linestyle='--',
            label='eMSN ΔAC2', zorder=4)
ax.legend(loc='center left', fontsize=fs.FONT_SIZE - 2, frameon=False,
          borderpad=0.2, handlelength=1.2)
ax.set_title('DRD1 + DRD2 co-expression', fontsize=fs.FONT_SIZE - 1)
style_axis(ax)

# ---- Panel 3: cotransmission -----
ax = axes[2]
ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)
ax.semilogx(DA, normalize_shared(ref_dMSN), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='dMSN', zorder=2)
ax.semilogx(DA, normalize_shared(ref_iMSN_FSK), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THIN, alpha=0.35, label='iMSN (FSK)', zorder=2)
ax.semilogx(DA, normalize_p3_focal(y3_dMSN_ado),
            color=fs.COLOR_GS, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
            label='dMSN + Ado', zorder=5)
ax.semilogx(DA, normalize_p3_focal(y3_iMSN_ado),
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
            label='iMSN + Ado', zorder=5)
ax.semilogx(DA, normalize_p3_focal(y3_eMSN_ado_AC2),
            color=COLOR_EMSN, lw=fs.LINE_WIDTH_THICK + 0.3, alpha=0.95,
            label='eMSN + Ado', zorder=5)
ax.semilogx(DA, normalize_p3_focal(y3_eMSN_ado_dAC2),
            color=COLOR_EMSN, lw=fs.LINE_WIDTH_THICK + 0.3, linestyle='--',
            label='eMSN + Ado ΔAC2', zorder=5)
ax.legend(loc='center left', fontsize=fs.FONT_SIZE - 2.5, frameon=False,
          borderpad=0.2, handlelength=1.2)
ax.set_title('Adenosine co-stimulation (10 µM)', fontsize=fs.FONT_SIZE - 1)
style_axis(ax)

fig.tight_layout()
OUT = HERE / 'triptych_combined'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
fig.savefig(f'{OUT}.pdf', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg,pdf}}')
