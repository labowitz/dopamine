#!/usr/bin/env python3
"""
PLOT 1 — Unary signaling: dMSN and iMSN ± AC2 (hypothetical).

Message: AC2 doesn't qualitatively change the response of pure D1 or pure D2
cells. The only visible effect is a small leftward EC50 shift on the dMSN
curve (because AC2 has a lower K_m than AC5, so it activates at lower D_Gs).
iMSN traces are essentially identical (DRD2 affinity sets EC50, not AC).

Normalisation: per-trace, divides each trace by its OWN dynamic range
(baseline-to-extremum). This makes all dMSN traces saturate at +1 and all
iMSN traces saturate at -1, so the EC50 difference is visually obvious
without normalisation artefacts.

Striatal CPM-scaled F values (no AC1):
  dMSN natural:  AC2 0.030, AC5 0.634, AC9 0.195
  iMSN natural:  AC2 0.007, AC5 0.634, AC9 0.187
  +AC2 hypothetical: AC2 set to 0.047 (eMSN level)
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

# ---------- Model ---------------------------------------------------------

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

# ---------- F profiles ----------------------------------------------------

# Striatal CPM-scaled F values (CORRECTED — dorsal striatum only, Cd + Put,
# matching bar chart in Fig 6A; NAc excluded because it has anomalous
# ADCY2 expression in dMSN clusters that skews the average upward).
F_dMSN_natural = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.182}
F_dMSN_plusAC2 = {**F_dMSN_natural, 'AC2': 0.047}     # eMSN-level (4.7× of dMSN)
F_iMSN_natural = {'AC2': 0.004, 'AC5': 0.634, 'AC9': 0.173}
F_iMSN_plusAC2 = {**F_iMSN_natural, 'AC2': 0.047}

# ---------- Receptor taus ------------------------------------------------

TAU_DRD1      = 900.0
TAU_DRD2_iMSN = max((900.0 - APC_BG) * ALPHA_SNAP, 0.0)

DA = np.logspace(-10, -3, 400)

def curve(F, tau_d1, tau_d2):
    return np.array([predict_cAMP(da, tau_d1, tau_d2, F) for da in DA])

y_dM_nat = curve(F_dMSN_natural, TAU_DRD1, 0.0)
y_dM_AC2 = curve(F_dMSN_plusAC2, TAU_DRD1, 0.0)
y_iM_nat = curve(F_iMSN_natural, 0.0, TAU_DRD2_iMSN)
y_iM_AC2 = curve(F_iMSN_plusAC2, 0.0, TAU_DRD2_iMSN)

def normalize_per_trace(y):
    """dMSN-like (rising) → 0..+1.  iMSN-like (falling) → 0..-1.
    Both start at 0 (baseline); curves point into their respective half-plane.
    """
    base = y[0]
    if y[-1] >= base:
        rng = max(y.max() - base, 1e-9)
    else:
        rng = max(base - y.min(), 1e-9)
    return (y - base) / rng

def ec50(y, da_array):
    base, sat = y[0], y[-1]
    half = base + 0.5 * (sat - base)
    if sat > base:
        ix = (y >= half).argmax()
    else:
        ix = (y <= half).argmax()
    if ix == 0: return float('nan')
    y0, y1 = y[ix-1], y[ix]
    x0, x1 = np.log10(da_array[ix-1]), np.log10(da_array[ix])
    if y1 == y0: return float(da_array[ix])
    frac = (half - y0) / (y1 - y0)
    return 10 ** (x0 + frac * (x1 - x0))

# ---------- Plot ---------------------------------------------------------

fig, ax = plt.subplots(figsize=(fs.cm_to_inch(8.5), fs.cm_to_inch(6.5)))

TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)

ax.semilogx(DA, normalize_per_trace(y_dM_nat), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THICK, alpha=0.55, label='dMSN', zorder=3)
ax.semilogx(DA, normalize_per_trace(y_dM_AC2), color=fs.COLOR_GS,
            lw=fs.LINE_WIDTH_THICK, linestyle='--', label='dMSN + AC2', zorder=4)
ax.semilogx(DA, normalize_per_trace(y_iM_nat), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THICK, alpha=0.55, label='iMSN', zorder=3)
ax.semilogx(DA, normalize_per_trace(y_iM_AC2), color=fs.COLOR_GI,
            lw=fs.LINE_WIDTH_THICK, linestyle='--', label='iMSN + AC2', zorder=4)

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
ax.legend(loc='center left', fontsize=fs.FONT_SIZE, frameon=False,
          borderpad=0.3, handlelength=1.5)

fig.tight_layout()
OUT = HERE / 'plot1_unary'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg}}')

# Diagnostics
print('\n--- EC50s (verifies the leftward shift on dMSN, none on iMSN) ---')
for name, y in [('dMSN natural', y_dM_nat), ('dMSN +AC2', y_dM_AC2),
                ('iMSN natural', y_iM_nat), ('iMSN +AC2', y_iM_AC2)]:
    print(f'  {name:22s}  baseline={y[0]:.4f}  sat={y[-1]:.4f}  '
          f'EC50={ec50(y, DA)*1e6:7.3f} µM')
