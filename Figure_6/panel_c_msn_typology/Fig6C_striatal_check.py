#!/usr/bin/env python3
"""
Sensitivity check for Fig 6C: re-render with STRIATAL F values (CPM-scaled
from CellxGene) and AC1 added, side-by-side with the current CHO-scaled
version.

Strategy:
  Top row    — current Fig 6C: CHO F values (F_AC5=0.634, F_AC2=0.139, F_AC9=0.227),
               no AC1.
  Bottom row — striatal F values from eMSN CPM data:
               F_AC1=0.034, F_AC2=0.047, F_AC5=0.634, F_AC9=0.128
               (anchored at F_AC5=0.634, scaled by CPM ratio relative to AC5).

For ΔAC2 panel: zero out F_AC2 in both versions.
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

# ---------- LOAD LOCKED PARAMETERS (CHO biochemistry stays the same) -------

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
GAMMA_GS = P['gamma']; K_SENS = P['K_sens']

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

# AC1 — literature placeholders (Gαs-stimulated, Gβγ-INHIBITED, no CHO data)
V1, K1, M1, EPS1, B1 = V6, K6, M6, 1.00, 0.0

# AC parameter dict (model AC name → params)
AC_BIOCHEM = {
    'AC1': {'V': V1, 'K': K1, 'm': M1, 'eps': EPS1, 'b': B1},
    'AC2': {'V': V7, 'K': K7, 'm': M7, 'eps': EPS7, 'b': B7},
    'AC5': {'V': V6, 'K': K6, 'm': M6, 'eps': EPS6, 'b': B6},
    'AC9': {'V': V9, 'K': K9, 'm': M9, 'eps': EPS9, 'b': B9},
}

APC_BG, ALPHA_SNAP = 297.0, 3.48

# ---------- MODEL -----------------------------------------------------------

def hill(x, K, m):
    if x <= 0 or K <= 0: return 0.0
    return x ** m / (x ** m + K ** m)

def rho(DA, Kd, n, rho0):
    if DA <= 0: return rho0
    return rho0 + (1 - rho0) * DA ** n / (DA ** n + Kd ** n)

def s_gi(DA, tau_drd2):
    r = rho(DA, KD_DRD2, NR_DRD2, RHO0_DRD2)
    D = max(tau_drd2, 0.0) * r
    return hill(D, KM_DRD2, M_DRD2)

def sensor(D):
    if D <= 0: return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_cAMP(DA, tau_drd1, tau_drd2, F_dict):
    """F_dict: {'AC1': F1, 'AC2': F2, 'AC5': F5, 'AC9': F9}"""
    rho_gs = rho(DA, KD_DRD1, NR_DRD1, RHO0_DRD1)
    D_Gs = tau_drd1 * rho_gs
    sgi = s_gi(DA, tau_drd2)
    D_tot = B0
    for name, F in F_dict.items():
        if F <= 0: continue
        p = AC_BIOCHEM[name]
        c = p['b'] + p['V'] * hill(D_Gs, p['K'], p['m'])
        c_e = c * max(1 - p['eps'] * sgi, 0.0)
        D_tot += F * c_e
    return sensor(D_tot)

# ---------- F-VALUE SETS ----------------------------------------------------

F_CHO_WT      = {'AC1': 0.0,    'AC2': 0.139,  'AC5': 0.634, 'AC9': 0.227}
F_CHO_DAC2    = {'AC1': 0.0,    'AC2': 0.00154,'AC5': 0.634, 'AC9': 0.227}  # 0.139*0.38^5.16

# Striatal eMSN CPM-scaled (from dr_ac_subgroup_CPM_striatal.csv 'unlab MSN both' clusters,
# anchored at F_AC5 = 0.634):
F_STR_WT      = {'AC1': 0.034, 'AC2': 0.047, 'AC5': 0.634, 'AC9': 0.128}
F_STR_DAC2    = {'AC1': 0.034, 'AC2': 0.0,   'AC5': 0.634, 'AC9': 0.128}

# Receptor traces
DRD1   = 900.0
DRD2_iMSN = 900.0
RATIOS = [(0.5, 'eMSN (DRD1-dominant)'),
          (1.0, 'eMSN (balanced)'),
          (2.0, 'eMSN (DRD2-dominant)')]
RATIO_COLORS = {0.5: '#2a9d8f', 1.0: '#d62728', 2.0: '#6a4c93'}

DA = np.logspace(-10, -3, 400)
def curve(t1, t2, F):
    return np.array([predict_cAMP(da, t1, t2, F) for da in DA])

def tau2_of(apc):
    return max((apc - APC_BG) * ALPHA_SNAP, 0.0)

# ---------- COMPUTE ---------------------------------------------------------

def build_panel(F):
    """Return dict of normalized traces for dMSN/eMSN(3 ratios)/iMSN."""
    y_d = curve(DRD1, 0.0, F)
    y_i = curve(0.0, tau2_of(DRD2_iMSN), F)
    pos = max(y_d.max() - y_d[0], 1e-9)
    neg = max(y_i[0] - y_i.min(), 1e-9)
    def normalize(y):
        base = y[0]; d = y - base
        return np.where(d >= 0, d/pos, d/neg)
    traces = {
        'dMSN': normalize(y_d),
        'iMSN': normalize(y_i),
    }
    for r, label in RATIOS:
        y = curve(DRD1, tau2_of(r * DRD1), F)
        traces[r] = (label, normalize(y))
    return traces, y_d, y_i, pos, neg

CHO_WT_traces,   CHO_WT_yd,   CHO_WT_yi,   _, _ = build_panel(F_CHO_WT)
CHO_DAC2_traces, *_                                 = build_panel(F_CHO_DAC2)
STR_WT_traces,   *_                                 = build_panel(F_STR_WT)
STR_DAC2_traces, *_                                 = build_panel(F_STR_DAC2)

# ---------- FIGURE: 2 rows × 2 cols ----------------------------------------

fig, axes = plt.subplots(
    2, 2,
    figsize=(fs.cm_to_inch(13.5), fs.cm_to_inch(11.0)),
    sharex=True, sharey=True,
)

TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

TITLES = {
    (0, 0): 'CHO-scaled F values (current Fig 6C)\nAC2-present',
    (0, 1): 'CHO-scaled F values\nΔAC2',
    (1, 0): 'Striatal CPM-scaled + AC1\nAC2-present (eMSN profile)',
    (1, 1): 'Striatal CPM-scaled + AC1\nΔAC2 (AC2 zeroed)',
}
PANELS = {
    (0, 0): CHO_WT_traces,
    (0, 1): CHO_DAC2_traces,
    (1, 0): STR_WT_traces,
    (1, 1): STR_DAC2_traces,
}

for (r, c), traces in PANELS.items():
    ax = axes[r, c]
    ax.axhspan(0, 1.15, facecolor=TINT_GS, zorder=0)
    ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
    ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)
    ax.semilogx(DA, traces['dMSN'], color=fs.COLOR_GS,
                lw=fs.LINE_WIDTH_THICK, label='dMSN (DRD1 only)', zorder=4)
    ax.semilogx(DA, traces['iMSN'], color=fs.COLOR_GI,
                lw=fs.LINE_WIDTH_THICK, label='iMSN (DRD2 only)', zorder=4)
    for ratio_key, (label, y) in [(k, v) for k, v in traces.items() if isinstance(k, float)]:
        ax.semilogx(DA, y, color=RATIO_COLORS[ratio_key],
                    lw=fs.LINE_WIDTH_THICK, label=label, zorder=5)
    ax.set_xlim(1e-10, 1e-3)
    ax.set_ylim(-1.15, 1.15)
    xticks = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
    xtick_labels = ['0', r'$10^{-9}$', r'$10^{-8}$', r'$10^{-7}$',
                    r'$10^{-6}$', r'$10^{-5}$', r'$10^{-4}$', r'$10^{-3}$']
    ax.xaxis.set_major_locator(FixedLocator(xticks))
    ax.xaxis.set_major_formatter(FixedFormatter(xtick_labels))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.tick_params(direction='in', which='both')
    ax.set_title(TITLES[(r, c)], fontsize=fs.FONT_SIZE)
    if r == 1: ax.set_xlabel('Dopamine (M)')
    if c == 0: ax.set_ylabel('cAMP response\n(normalised)')

axes[0, 0].legend(loc='upper left', fontsize=fs.FONT_SIZE - 2, borderpad=0.3, handlelength=1.2)

fig.suptitle(
    'Fig 6C sensitivity to F values — CHO baseline vs striatal CPM-scaled',
    fontsize=fs.FONT_SIZE, y=1.01,
)
fig.tight_layout()

OUT = HERE / 'Fig6C_striatal_check'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg}}')

# ---------- METRICS COMPARISON --------------------------------------------

def metrics(y):
    base, sat = y[0], y[-1]
    half = base + 0.5 * (sat - base)
    if sat > base:
        above = np.where(y >= half)[0]
    else:
        above = np.where(y <= half)[0]
    if len(above) and above[0] > 0:
        idx = above[0]
        y0, y1 = y[idx-1], y[idx]
        x0, x1 = np.log10(DA[idx-1]), np.log10(DA[idx])
        frac = (half - y0)/(y1 - y0) if y1 != y0 else 0.5
        ec = 10**(x0 + frac*(x1 - x0)) * 1e6
    else:
        ec = float('nan')
    return sat, ec

print('\n--- AC2-present comparison ---')
print(f'{"trace":>22s} | {"CHO sat":>7s} {"CHO EC50":>9s} | {"STR sat":>7s} {"STR EC50":>9s}')
for key in ['dMSN', 0.5, 1.0, 2.0, 'iMSN']:
    if isinstance(key, float):
        cho_label, cho_y = CHO_WT_traces[key]
        str_label, str_y = STR_WT_traces[key]
        name = cho_label
    else:
        cho_y = CHO_WT_traces[key]; str_y = STR_WT_traces[key]
        name = key
    cho_sat, cho_ec = metrics(cho_y)
    str_sat, str_ec = metrics(str_y)
    print(f'{name:>22s} | {cho_sat:>+7.3f} {cho_ec:>9.3f} | {str_sat:>+7.3f} {str_ec:>9.3f}')

print('\n--- ΔAC2 comparison ---')
print(f'{"trace":>22s} | {"CHO sat":>7s} {"CHO EC50":>9s} | {"STR sat":>7s} {"STR EC50":>9s}')
for key in ['dMSN', 0.5, 1.0, 2.0, 'iMSN']:
    if isinstance(key, float):
        cho_label, cho_y = CHO_DAC2_traces[key]
        str_label, str_y = STR_DAC2_traces[key]
        name = cho_label
    else:
        cho_y = CHO_DAC2_traces[key]; str_y = STR_DAC2_traces[key]
        name = key
    cho_sat, cho_ec = metrics(cho_y)
    str_sat, str_ec = metrics(str_y)
    print(f'{name:>22s} | {cho_sat:>+7.3f} {cho_ec:>9.3f} | {str_sat:>+7.3f} {str_ec:>9.3f}')
