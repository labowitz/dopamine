#!/usr/bin/env python3
"""
Three-panel MSN signaling story:
  Plot 1 — Unary signaling (dMSN / iMSN ± AC2): AC2 doesn't qualitatively
           matter for pure D1 or pure D2 cells.
  Plot 2 — Co-expression (eMSN ± AC2): AC2 is critical; without it the
           response collapses at DRD2-dominance.
  Plot 3 — Co-transmission (dopamine + adenosine):
           A) iMSN: ADORA2A (Gs) competes with DRD2 (Gi). Without AC2,
              adenosine-driven Gs signal is attenuated by dopamine.
           B) eMSN: ADORA1 (Gi) costimulation adds Gi tone to an AC2-
              equipped cell. Amplitude drops modestly but stays graded.

Conventions:
  - Striatal CPM-scaled F values (no AC1, since user requested ignoring it)
  - dMSN:  F_AC2=0.030, F_AC5=0.634, F_AC9=0.195
  - iMSN:  F_AC2=0.007, F_AC5=0.634, F_AC9=0.187
  - eMSN:  F_AC2=0.047, F_AC5=0.634, F_AC9=0.128
  - "+AC2" hypotheticals use eMSN-level AC2 (0.047)
  - "-AC2" counterfactual uses iMSN-level AC2 (0.007)

  - Adenosine receptors modeled as DRD1/DRD2 analogs:
      ADORA1  → Gαi (like DRD2); Kd = 10 nM
      ADORA2A → Gαs (like DRD1); Kd = 150 nM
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

# ---------- LOAD LOCKED CHO BIOCHEMISTRY -----------------------------------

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

# Adenosine receptor parameters (literature defaults, simple operational form)
KD_A1   = 10e-9   # ADORA1 — high-affinity Gαi-coupled
KD_A2A  = 150e-9  # ADORA2A — Gαs-coupled
N_A1    = 1.0
N_A2A   = 1.0
RHO0_A  = 0.005

# ---------- MODEL (extended for adenosine costimulation) -------------------

def hill(x, K, m):
    if x <= 0 or K <= 0: return 0.0
    return x ** m / (x ** m + K ** m)

def rho(L, Kd, n, rho0):
    if L <= 0: return rho0
    return rho0 + (1 - rho0) * L ** n / (L ** n + Kd ** n)

def sensor(D):
    if D <= 0: return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_cAMP(DA, Ado, tau_drd1, tau_drd2, tau_A1, tau_A2A, F_dict):
    rho_drd1 = rho(DA,  KD_DRD1, NR_DRD1, RHO0_DRD1)
    rho_drd2 = rho(DA,  KD_DRD2, NR_DRD2, RHO0_DRD2)
    rho_A1   = rho(Ado, KD_A1,   N_A1,    RHO0_A)
    rho_A2A  = rho(Ado, KD_A2A,  N_A2A,   RHO0_A)

    D_Gs = tau_drd1 * rho_drd1 + tau_A2A * rho_A2A
    D_Gi = tau_drd2 * rho_drd2 + tau_A1  * rho_A1

    sgi = hill(D_Gi, KM_DRD2, M_DRD2)

    D_tot = B0
    for name, F in F_dict.items():
        if F <= 0: continue
        p = AC_BIOCHEM[name]
        c   = p['b'] + p['V'] * hill(D_Gs, p['K'], p['m'])
        c_e = c * max(1 - p['eps'] * sgi, 0.0)
        D_tot += F * c_e
    return sensor(D_tot)

# ---------- F PROFILES (striatal CPM-scaled, no AC1) -----------------------

# Dorsal striatum (Cd + Put), matching the Fig 6A bar chart
F_dMSN_natural   = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.182}
F_iMSN_natural   = {'AC2': 0.004, 'AC5': 0.634, 'AC9': 0.173}
F_eMSN_natural   = {'AC2': 0.047, 'AC5': 0.634, 'AC9': 0.128}
F_dMSN_plusAC2   = {**F_dMSN_natural, 'AC2': 0.047}    # hypothetical (eMSN-level)
F_iMSN_plusAC2   = {**F_iMSN_natural, 'AC2': 0.047}    # hypothetical
F_eMSN_minusAC2  = {**F_eMSN_natural, 'AC2': 0.010}    # dMSN-level AC2 (counterfactual)

# ---------- RECEPTOR TAU VALUES (consistent with Fig 6C convention) --------

TAU_DRD1   = 900.0                                  # high DRD1 expression
TAU_DRD2_iMSN = max((900.0 - APC_BG) * ALPHA_SNAP, 0.0)  # high DRD2 (5728)
TAU_A2A_iMSN = 1500.0                                # iMSN-level ADORA2A
TAU_A1_baseline = 500.0                              # All MSNs have similar ADORA1 (~25 CPM)

DA  = np.logspace(-10, -3, 400)
ADO_NONE       = 0.0
ADO_SATURATING = 1e-5    # 10 µM — saturating for both A1 and A2A

def curve(F, DA_sweep, Ado_fixed, tau_drd1, tau_drd2, tau_A1, tau_A2A):
    return np.array([
        predict_cAMP(da, Ado_fixed, tau_drd1, tau_drd2, tau_A1, tau_A2A, F)
        for da in DA_sweep
    ])

# ---------- Normalization (Fig 6C convention) -----------------------------
# Per-trace baseline subtraction, divide by shared pos/neg norms anchored to
# the natural dMSN dynamic range (+1) and natural iMSN dynamic range (-1).
# This is used ONLY for Plots 1 & 2. Plot 3 uses absolute cAMP because
# adenosine cotransmission shifts baselines out of the [-1,+1] window.
def normalize_to_dMSN(y, y_dMSN_ref, y_iMSN_ref):
    base = y[0]
    pos = max(y_dMSN_ref.max() - y_dMSN_ref[0], 1e-9)
    neg = max(y_iMSN_ref[0] - y_iMSN_ref.min(), 1e-9)
    d = y - base
    return np.where(d >= 0, d / pos, d / neg)

# ---------- COMPUTE ALL TRACES ---------------------------------------------

# Reference for normalization: dMSN at natural AC, no adenosine
ref_dMSN = curve(F_dMSN_natural,  DA, ADO_NONE, TAU_DRD1, 0.0,           TAU_A1_baseline, 0.0)
ref_iMSN = curve(F_iMSN_natural,  DA, ADO_NONE, 0.0,      TAU_DRD2_iMSN, TAU_A1_baseline, 0.0)

# ===== Plot 1: dMSN / iMSN ± AC2 =====
y_dMSN_natural   = curve(F_dMSN_natural,  DA, ADO_NONE, TAU_DRD1, 0.0, TAU_A1_baseline, 0.0)
y_dMSN_plusAC2   = curve(F_dMSN_plusAC2,  DA, ADO_NONE, TAU_DRD1, 0.0, TAU_A1_baseline, 0.0)
y_iMSN_natural   = curve(F_iMSN_natural,  DA, ADO_NONE, 0.0, TAU_DRD2_iMSN, TAU_A1_baseline, 0.0)
y_iMSN_plusAC2   = curve(F_iMSN_plusAC2,  DA, ADO_NONE, 0.0, TAU_DRD2_iMSN, TAU_A1_baseline, 0.0)

# ===== Plot 2: eMSN ± AC2, three ratios =====
RATIOS = [0.5, 1.0, 2.0]
eMSN_natural_byratio   = {}
eMSN_minusAC2_byratio  = {}
for r in RATIOS:
    drd2_apc = r * TAU_DRD1   # use TAU_DRD1=900 as base, ratio*900 as DRD2
    tau_d2   = max((drd2_apc - APC_BG) * ALPHA_SNAP, 0.0)
    eMSN_natural_byratio[r]  = curve(F_eMSN_natural,  DA, ADO_NONE, TAU_DRD1, tau_d2, TAU_A1_baseline, 0.0)
    eMSN_minusAC2_byratio[r] = curve(F_eMSN_minusAC2, DA, ADO_NONE, TAU_DRD1, tau_d2, TAU_A1_baseline, 0.0)

# ===== Plot 3A: iMSN, dopamine sweep ± saturating adenosine =====
y_iMSN_noado     = curve(F_iMSN_natural, DA, ADO_NONE,       0.0, TAU_DRD2_iMSN, TAU_A1_baseline, TAU_A2A_iMSN)
y_iMSN_withado   = curve(F_iMSN_natural, DA, ADO_SATURATING, 0.0, TAU_DRD2_iMSN, TAU_A1_baseline, TAU_A2A_iMSN)
# Hypothetical: iMSN equipped with AC2 (eMSN-level)
y_iMSN_AC2_withado = curve(F_iMSN_plusAC2, DA, ADO_SATURATING, 0.0, TAU_DRD2_iMSN, TAU_A1_baseline, TAU_A2A_iMSN)

# ===== Plot 3B: eMSN at balanced ratio, dopamine sweep ± saturating adenosine =====
tau_d2_balanced = max((TAU_DRD1 - APC_BG) * ALPHA_SNAP, 0.0)
y_eMSN_noado    = curve(F_eMSN_natural, DA, ADO_NONE,       TAU_DRD1, tau_d2_balanced, TAU_A1_baseline, 0.0)
y_eMSN_withado  = curve(F_eMSN_natural, DA, ADO_SATURATING, TAU_DRD1, tau_d2_balanced, TAU_A1_baseline, 0.0)

# ---------- FIGURE ---------------------------------------------------------

fig, axes = plt.subplots(
    1, 3,
    figsize=(fs.cm_to_inch(20.0), fs.cm_to_inch(6.0)),
    sharey=False,
)

TINT_GS = (*tuple(int(fs.COLOR_GS[i:i+2], 16)/255 for i in (1, 3, 5)), 0.08)
TINT_GI = (*tuple(int(fs.COLOR_GI[i:i+2], 16)/255 for i in (1, 3, 5)), 0.10)

# ---- PLOT 1 ----
ax = axes[0]
ax.axhspan(0, 1.0, facecolor=TINT_GS, zorder=0)

# dMSN traces
ax.semilogx(DA, normalize_to_dMSN(y_dMSN_natural, ref_dMSN, ref_iMSN),
            color=fs.COLOR_GS, lw=fs.LINE_WIDTH_THICK, label='dMSN (natural)', zorder=4)
ax.semilogx(DA, normalize_to_dMSN(y_dMSN_plusAC2, ref_dMSN, ref_iMSN),
            color=fs.COLOR_GS, lw=fs.LINE_WIDTH_THICK, linestyle='--', label='dMSN +AC2 (hypothetical)', zorder=3)
# iMSN traces
ax.semilogx(DA, normalize_to_dMSN(y_iMSN_natural, ref_dMSN, ref_iMSN),
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH_THICK, label='iMSN (natural)', zorder=4)
ax.semilogx(DA, normalize_to_dMSN(y_iMSN_plusAC2, ref_dMSN, ref_iMSN),
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH_THICK, linestyle='--', label='iMSN +AC2 (hypothetical)', zorder=3)

ax.set_title('Unary signaling\nAC2 doesn\'t change response shape', fontsize=fs.FONT_SIZE)
ax.set_ylabel('cAMP response\n(normalised, Plots 1-2)')

# ---- PLOT 2 ----
ax = axes[1]
ax.axhspan(0, 1.0, facecolor=TINT_GS, zorder=0)

# dMSN / iMSN reference traces (thin, for orientation)
ax.semilogx(DA, normalize_to_dMSN(y_dMSN_natural, ref_dMSN, ref_iMSN),
            color=fs.COLOR_GS, lw=fs.LINE_WIDTH, alpha=0.55, zorder=2)
ax.semilogx(DA, normalize_to_dMSN(y_iMSN_natural, ref_dMSN, ref_iMSN),
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH, alpha=0.55, zorder=2)

RATIO_COLORS = {0.5: '#2a9d8f', 1.0: '#d62728', 2.0: '#6a4c93'}
RATIO_LABELS = {0.5: 'DRD1-dominant', 1.0: 'balanced', 2.0: 'DRD2-dominant'}
for r in RATIOS:
    c = RATIO_COLORS[r]
    ax.semilogx(DA, normalize_to_dMSN(eMSN_natural_byratio[r], ref_dMSN, ref_iMSN),
                color=c, lw=fs.LINE_WIDTH_THICK, label=f'eMSN {RATIO_LABELS[r]} (+AC2)', zorder=5)
    ax.semilogx(DA, normalize_to_dMSN(eMSN_minusAC2_byratio[r], ref_dMSN, ref_iMSN),
                color=c, lw=fs.LINE_WIDTH_THICK, linestyle='--', zorder=4)

ax.set_title('Co-expression (eMSN)\nAC2 buffers integration; ΔAC2 collapses', fontsize=fs.FONT_SIZE)

# ---- PLOT 3 ---- (absolute cAMP, since adenosine shifts baselines off-scale)
ax = axes[2]
ax.axhspan(0, 1.0, facecolor=TINT_GS, zorder=0)

# iMSN, no adenosine baseline
ax.semilogx(DA, y_iMSN_noado,
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH, alpha=0.6,
            label='iMSN, no adenosine', zorder=3)
# iMSN + adenosine: Gs rescue partial, gets crushed by DA
ax.semilogx(DA, y_iMSN_withado,
            color=fs.COLOR_GI, lw=fs.LINE_WIDTH_THICK, linestyle='-',
            label='iMSN + adenosine (no AC2)', zorder=5)
# Hypothetical iMSN with AC2: shows what AC2 would buy
ax.semilogx(DA, y_iMSN_AC2_withado,
            color='#FFB347', lw=fs.LINE_WIDTH_THICK, linestyle='--',
            label='iMSN +AC2 + adenosine (hyp.)', zorder=4)

# eMSN + adenosine: ADORA1 adds Gi tone, attenuates but stays graded
ax.semilogx(DA, y_eMSN_noado,
            color='#7E4FBF', lw=fs.LINE_WIDTH, alpha=0.6,
            label='eMSN, no adenosine', zorder=3)
ax.semilogx(DA, y_eMSN_withado,
            color='#7E4FBF', lw=fs.LINE_WIDTH_THICK,
            label='eMSN + adenosine', zorder=5)

ax.set_title('Co-transmission (DA + adenosine)\nADORA2A/D2 cancel in iMSN; ADORA1 mildly drags eMSN', fontsize=fs.FONT_SIZE)
ax.set_ylabel('cAMP signal\n(sensor output, absolute)', fontsize=fs.FONT_SIZE)
ax.yaxis.set_label_position('right')
ax.yaxis.tick_right()

# ---- common formatting ----
for i, ax in enumerate(axes):
    ax.set_xlabel('Dopamine (M)')
    ax.set_xlim(1e-10, 1e-3)
    if i < 2:
        ax.set_ylim(-1.15, 1.15)
        ax.axhspan(-1.15, 0, facecolor=TINT_GI, zorder=0)
        ax.axhline(0, color='0.4', lw=fs.LINE_WIDTH_THIN, zorder=1)
    else:
        ax.set_ylim(-0.02, 1.0)
    xticks = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
    xtick_labels = ['0', r'$10^{-9}$', r'$10^{-8}$', r'$10^{-7}$',
                    r'$10^{-6}$', r'$10^{-5}$', r'$10^{-4}$', r'$10^{-3}$']
    ax.xaxis.set_major_locator(FixedLocator(xticks))
    ax.xaxis.set_major_formatter(FixedFormatter(xtick_labels))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.tick_params(direction='in', which='both')
    ax.legend(loc='upper left' if i == 0 else ('best' if i == 1 else 'lower right'),
              fontsize=fs.FONT_SIZE - 2.5,
              borderpad=0.3, handlelength=1.2)

fig.suptitle(
    'MSN signaling triptych: AC2 is dispensable for unary D1/D2 signaling, '
    'critical for D1+D2 co-expression, and decisive in dopamine + adenosine co-transmission',
    fontsize=fs.FONT_SIZE, y=1.02,
)
fig.tight_layout()

OUT = HERE / 'triptych_msn_signaling'
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
fig.savefig(f'{OUT}.pdf', bbox_inches='tight')
print(f'Saved {OUT}.{{png,svg,pdf}}')

# ---------- diagnostic table ----------------------------------------------
def metrics(y, dMSN_ref, iMSN_ref):
    yn = normalize_to_dMSN(y, dMSN_ref, iMSN_ref)
    return yn[0], yn[-1]

print('\n--- Saturating amplitudes (normalised) ---')
print('Plot 1 — unary signaling:')
for name, y in [('dMSN natural', y_dMSN_natural), ('dMSN +AC2', y_dMSN_plusAC2),
                ('iMSN natural', y_iMSN_natural), ('iMSN +AC2', y_iMSN_plusAC2)]:
    b, s = metrics(y, ref_dMSN, ref_iMSN)
    print(f'  {name:30s}  baseline={b:+.3f}  sat={s:+.3f}')

print('\nPlot 2 — eMSN ratios:')
for r in RATIOS:
    bn, sn = metrics(eMSN_natural_byratio[r], ref_dMSN, ref_iMSN)
    bd, sd = metrics(eMSN_minusAC2_byratio[r], ref_dMSN, ref_iMSN)
    print(f'  ratio {r}: +AC2 sat={sn:+.3f}   -AC2 sat={sd:+.3f}')

print('\nPlot 3 — costimulation:')
for name, y in [('iMSN no ado', y_iMSN_noado), ('iMSN + ado', y_iMSN_withado),
                ('iMSN +AC2 + ado (hyp)', y_iMSN_AC2_withado),
                ('eMSN no ado', y_eMSN_noado), ('eMSN + ado', y_eMSN_withado)]:
    b, s = metrics(y, ref_dMSN, ref_iMSN)
    print(f'  {name:30s}  baseline={b:+.3f}  sat={s:+.3f}')
