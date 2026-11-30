#!/usr/bin/env python3
"""
Figure 6C — MSN typology, paper-grade (PORTABLE BUNDLE).

Two panels showing how adenylyl-cyclase composition reshapes the dopamine
integration of an eccentric MSN (eMSN) as a function of DRD1:DRD2
stoichiometry.

Left  — AC5 + AC9 + AC2 (AC2 buffers eMSN integration):
        AC2 buffers the cell against Gαi-mediated collapse, so the eMSN
        response remains a graded, productive integrator across the entire
        DRD2/DRD1 stoichiometry range.

Right — AC5 + AC9 only (ΔAC2: eMSN collapses):
        Removing AC2 unmasks a steep stoichiometry dependence — at DRD2-
        dominant ratios the eMSN response collapses toward silence, because
        Gαi suppression of AC5 has no Gβγ-coupled amplifier to compensate.

Conventions:
  • Arial 7 pt everywhere (figure_style.FONT_SIZE).
  • Gs/DRD1 orange, Gi/DRD2 blue (figure_style.COLOR_GS / COLOR_GI), used
    both for the receptor-only reference traces and as light background
    tints for the positive/negative response regions.
  • Width: 12.25 cm (sub-full-width for thesis Figure 6 layout).
  • Saved at 600 DPI; SVG, PDF, PNG.

Model & parameters: identical to panel_E_combo_predict — per-AC
isoform-resolved sum with Gi multipliers per isoform, sensor saturation.
ALL parameters loaded from local data/ JSONs (copied from
panel_e_combo_predict/data/ at bundle creation time). NO retuning here.
This bundle is fully self-contained: drop anywhere and it runs.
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
GAMMA_GS = P['gamma']
K_SENS   = P['K_sens']

with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
Y_MAX, N_SENS = SENS['y_max'], SENS['n_sens']

with open(DATA / 'Fig2c_DRD1_params.json') as f:
    PD1 = json.load(f)['baseline']['params']
KD_DRD1   = _val(PD1['Kd'])
NR_DRD1   = _val(PD1['n'])
RHO0_DRD1 = _val(PD1['rho0'])

with open(DATA / 'Fig2c_DRD2_params.json') as f:
    PD2 = json.load(f)['baseline']['params']
KD_DRD2   = _val(PD2['Kd'])
NR_DRD2   = _val(PD2['n'])
RHO0_DRD2 = _val(PD2['rho0'])
KM_DRD2   = _val(PD2['Km'])
M_DRD2    = _val(PD2['m'])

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
BETA = GIFIT['locked_params']['beta']

# Endogenous AC mRNA fractions (WT) with γ_Gs scaling
F6_WT, F7_WT, F9_WT = 0.634, 0.139, 0.227

# panel-E τ_DRD2 conversion constants (from panel_e_combo_predict)
APC_BG, ALPHA_SNAP = 297.0, 3.48

# ---------- MODEL (predict_cAMP body, identical to panel_e_combo_predict) ---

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

def predict_cAMP(DA, tau_drd1, tau_drd2, F6, F7, F9):
    rho_gs = rho(DA, KD_DRD1, NR_DRD1, RHO0_DRD1)
    D_Gs = tau_drd1 * rho_gs
    sgi = s_gi(DA, tau_drd2)
    c6 = B6 + V6 * hill(D_Gs, K6, M6)
    c7 = B7 + V7 * hill(D_Gs, K7, M7)
    c9 = B9 + V9 * hill(D_Gs, K9, M9)
    c6e = c6 * max(1 - EPS6 * sgi, 0.0)
    c7e = c7 * max(1 - EPS7 * sgi, 0.0) + BETA * V7 * sgi
    c9e = c9 * max(1 - EPS9 * sgi, 0.0)
    D_tot = B0 + F6 * c6e + F7 * c7e + F9 * c9e
    return sensor(D_tot)

def ac_fractions(r6, r7, r9):
    """qPCR retentions → effective AC fractions with γ_Gs scaling."""
    return (F6_WT * r6 ** GAMMA_GS,
            F7_WT * r7 ** GAMMA_GS,
            F9_WT * r9 ** GAMMA_GS)

# ---------- SIMULATION SETUP ------------------------------------------------

F_WT   = ac_fractions(1.00, 1.00, 1.00)
F_DAC2 = ac_fractions(1.00, 0.38, 1.00)

DA = np.logspace(-10, -3, 400)
DRD1      = 900.0
DRD2_iMSN = 900.0   # matched expression for iMSN reference

RATIOS = [
    (0.5, 'eMSN (DRD1-dominant)'),
    (1.0, 'eMSN (balanced)'),
    (2.0, 'eMSN (DRD2-dominant)'),
]
RATIO_COLORS = {
    0.5: '#2a9d8f',   # teal-green
    1.0: '#d62728',   # red
    2.0: '#6a4c93',   # deep purple
}

def curve(t1, t2, F):
    return np.array([predict_cAMP(da, t1, t2, *F) for da in DA])

y_dMSN_wt   = curve(DRD1, 0.0, F_WT)
y_dMSN_dac2 = curve(DRD1, 0.0, F_DAC2)
tau2_iMSN   = max((DRD2_iMSN - APC_BG) * ALPHA_SNAP, 0.0)
y_iMSN_wt   = curve(0.0, tau2_iMSN, F_WT)
y_iMSN_dac2 = curve(0.0, tau2_iMSN, F_DAC2)

def norm_factors(y_d, y_i):
    pos = max(y_d.max() - y_d[0], 1e-9)
    neg = max(y_i[0] - y_i.min(), 1e-9)
    return pos, neg

pos_wt,   neg_wt   = norm_factors(y_dMSN_wt,   y_iMSN_wt)
pos_dac2, neg_dac2 = norm_factors(y_dMSN_dac2, y_iMSN_dac2)

def normalize(y, pos, neg, base):
    d = y - base
    return np.where(d >= 0, d / pos, d / neg)

# ---------- FIGURE ----------------------------------------------------------

PANEL_WIDTH_CM = 12.25
PANEL_HEIGHT_CM = 5.5
fig, axes = plt.subplots(
    1, 2,
    figsize=(fs.cm_to_inch(PANEL_WIDTH_CM), fs.cm_to_inch(PANEL_HEIGHT_CM)),
    sharey=True,
)

# Light tints for positive (Gs/DRD1, orange) / negative (Gi/DRD2, blue) regions
TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

PANEL_TITLES = [
    'AC5 + AC9 + AC2\n(AC2 buffers eMSN integration)',
    'AC5 + AC9 only\n(ΔAC2: eMSN collapses)',
]

for ax, title, F, y_d, y_i, pos, neg in zip(
    axes,
    PANEL_TITLES,
    [F_WT, F_DAC2],
    [y_dMSN_wt,   y_dMSN_dac2],
    [y_iMSN_wt,   y_iMSN_dac2],
    [pos_wt,      pos_dac2],
    [neg_wt,      neg_dac2],
):
    # Background tints
    ax.axhspan(0,    1.15, facecolor=TINT_GS, zorder=0)
    ax.axhspan(-1.15, 0,   facecolor=TINT_GI, zorder=0)
    ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)

    # dMSN / iMSN reference traces
    ax.semilogx(DA, normalize(y_d, pos, neg, y_d[0]),
                color=fs.COLOR_GS, lw=fs.LINE_WIDTH_THICK,
                label='dMSN (DRD1 only)', zorder=4)
    ax.semilogx(DA, normalize(y_i, pos, neg, y_i[0]),
                color=fs.COLOR_GI, lw=fs.LINE_WIDTH_THICK,
                label='iMSN (DRD2 only)', zorder=4)

    # Three eMSN ratio traces
    for r, label in RATIOS:
        tau2 = max((r * DRD1 - APC_BG) * ALPHA_SNAP, 0.0)
        y = curve(DRD1, tau2, F)
        ax.semilogx(DA, normalize(y, pos, neg, y[0]),
                    color=RATIO_COLORS[r], lw=fs.LINE_WIDTH_THICK,
                    label=label, zorder=5)

    # Axes formatting — "0" instead of 10^-10
    ax.set_xlim(1e-10, 1e-3)
    ax.set_ylim(-1.15, 1.15)
    xticks = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
    xtick_labels = ['0', r'$10^{-9}$', r'$10^{-8}$', r'$10^{-7}$',
                    r'$10^{-6}$', r'$10^{-5}$', r'$10^{-4}$', r'$10^{-3}$']
    ax.xaxis.set_major_locator(FixedLocator(xticks))
    ax.xaxis.set_major_formatter(FixedFormatter(xtick_labels))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.tick_params(direction='in', which='both')
    ax.set_title(title, fontsize=fs.FONT_SIZE)
    ax.set_xlabel('Dopamine (M)')

axes[0].set_ylabel('cAMP response\n(normalised to dMSN / iMSN limits)')
axes[0].legend(loc='upper left', fontsize=fs.FONT_SIZE - 1,
               borderpad=0.4, handlelength=1.5)

# Save
OUT = HERE / 'Fig6C_msn_typology'
fig.savefig(f'{OUT}.png', dpi=600, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
fig.savefig(f'{OUT}.pdf', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg,pdf}}')

# Diagnostic table
def metrics(y, pos, neg):
    yn = normalize(y, pos, neg, y[0])
    base, sat = yn[0], yn[-1]
    half = base + 0.5 * (sat - base)
    above = np.where(yn >= half if sat > base else yn <= half)[0]
    if len(above) and above[0] > 0:
        idx = above[0]
        y0, y1 = yn[idx-1], yn[idx]
        x0, x1 = np.log10(DA[idx-1]), np.log10(DA[idx])
        frac = (half - y0) / (y1 - y0) if y1 != y0 else 0.5
        ec = 10 ** (x0 + frac * (x1 - x0)) * 1e6
    else:
        ec = float('nan')
    return sat, ec

print('\n--- Saturating amplitudes & EC50s ---')
for cond_name, F, y_d, y_i, pos, neg in [
    ('AC2-present', F_WT,   y_dMSN_wt,   y_iMSN_wt,   pos_wt,   neg_wt),
    ('ΔAC2',         F_DAC2, y_dMSN_dac2, y_iMSN_dac2, pos_dac2, neg_dac2),
]:
    print(f'\n{cond_name}:')
    s, e = metrics(y_d, pos, neg)
    print(f'  dMSN                       sat={s:+.3f}  EC50={e:7.3f} µM')
    for r, label in RATIOS:
        tau2 = max((r * DRD1 - APC_BG) * ALPHA_SNAP, 0.0)
        y = curve(DRD1, tau2, F)
        s, e = metrics(y, pos, neg)
        print(f'  {label:25s}  sat={s:+.3f}  EC50={e:7.3f} µM')
    s, e = metrics(y_i, pos, neg)
    print(f'  iMSN                       sat={s:+.3f}  EC50={e:7.3f} µM')
