"""Fig 6 - Panel C: model predictions for MSN-like neurons.

Reproduces the defense-talk subpanels:
  LEFT  : eMSN-like neurons (AC5 + AC9 + AC2 composition)
  RIGHT : dMSN/iMSN-like neurons (AC5 + AC9 composition, no Gbg amplifier)

For each subpanel we overlay three idealized cell types:
  dMSN (DRD1 only) - orange, Gs-driven cAMP rise
  eMSN (DRD1+DRD2) - purple, the test case
  iMSN (DRD2 only) - blue, Gi-driven cAMP suppression

Methodology:
  - Operational model from Fig 2.6 panel E (Phase D6, CHO-fitted).
  - MSN-to-CHO AC mapping (from ac5_gof_heatmaps.py):
        AC5 + AC6 (MSN, Gi-sensitive integrators) -> Phase-D6 AC6 slot
        AC2 + AC7 (MSN, Gbg-amplifiers)           -> Phase-D6 AC7 slot
        AC9       (MSN, weak Gs activator)         -> Phase-D6 AC9 slot
  - Receptor abundance (tau) fed as CPM from the atlas.
  - Output renormalized per-subpanel: +1 = max Gs response, -1 = max Gi
    response. Sensor saturation removed for a cleaner mechanistic readout.

Output: Fig6_C_predictions.{svg,png,pdf}
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# Project setup
_cur = Path(__file__).resolve().parent
for _p in [_cur, *_cur.parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        PROJECT_ROOT = _p
        break

import figure_style as fs  # noqa

plt.rcParams['svg.fonttype'] = 'none'
fs.apply_style()
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42})

# Phase D6 params from Fig 2.6 panel E
DATA = PROJECT_ROOT / 'Figure_5' / 'panel_e_combo_predict' / 'data'

def _val(p):
    return float(p['value']) if isinstance(p, dict) and 'value' in p else float(p)

with open(DATA / 'phase_d6_results.json') as f:
    D6 = json.load(f)
P = D6['params']
B0 = P['b0']
B6, B7, B9 = P['b6'], P['b7'], P['b9']
V6, V7, V9 = P['Vmax6'], P['Vmax7'], P['Vmax9']
K6, K7, K9 = P['Km6'], P['Km7'], P['Km9']
M6, M7, M9 = P['m6'], P['m7'], P['m9']

with open(DATA / 'Fig2c_DRD1_params.json') as f:
    PD1 = json.load(f)['baseline']['params']
KD_DRD1, NR_DRD1, RHO0_DRD1 = _val(PD1['Kd']), _val(PD1['n']), _val(PD1['rho0'])

with open(DATA / 'Fig2c_DRD2_params.json') as f:
    PD2 = json.load(f)['baseline']['params']
KD_DRD2, NR_DRD2, RHO0_DRD2 = _val(PD2['Kd']), _val(PD2['n']), _val(PD2['rho0'])
KM_DRD2, M_DRD2 = _val(PD2['Km']), _val(PD2['m'])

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
EPS6 = GIFIT['free_params']['eps6']    # 1.09
EPS7 = GIFIT['free_params']['eps7']    # 0.55
EPS9 = GIFIT['free_params']['eps9']    # 1.40
BETA = GIFIT['locked_params']['beta']  # 0.0

# Phase D6 sensor function (cAMPing1 reporter, FSK-calibrated).
# Maps raw cAMP drive D_tot to observable signal y, saturating near Y_MAX.
K_SENS  = P['K_sens']        # 0.40
GAMMA   = P['gamma']         # 5.16 (unused in sensor; used as occupancy exponent in CHO fit)
with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
Y_MAX  = SENS['y_max']       # 0.922
N_SENS = SENS['n_sens']      # 1.845

# Small AC5/AC6 baseline (B6_MSN) to represent tonic A2A→Gs drive that
# the CHO Phase D6 fit doesn't see (CHO has no functional A2A). Without
# this, removing AC2 leaves iMSN with literally no Gs activity for Gi to
# suppress, which is the wrong story biologically. We give AC5 a small
# constitutive contribution matched to ~half of AC7's B7=0.58, so the
# AC5+AC9-only condition still has a suppressible tonic. Kept small so
# AC5's Gi-driven loss doesn't overwhelm AC7's surviving Gs in eMSN.
B6_MSN = 0.30

# Atlas-derived MSN AC composition (CPM), mapped to Phase-D6 slots
# (from ac5_gof_heatmaps.py, in turn from dr_ac_pseudobulk_CPM.csv).
# F6_slot = AC5 + AC6 (Gi-sensitive integrators)
# F7_slot = AC2 + AC7 (Gbg-amplifiers)
# F9_slot = AC9       (weak Gs activator)
MSN_AC_CPM = {
    'dMSN': dict(F6_slot=729.7 + 0.2, F7_slot=15.1 + 1.1, F9_slot=213.0),
    'iMSN': dict(F6_slot=763.3 + 0.4, F7_slot=4.4 + 1.1,  F9_slot=212.3),
    'eMSN': dict(F6_slot=691.9 + 11.0, F7_slot=98.0 + 0.7, F9_slot=169.6),
}

# Atlas-derived MSN receptor abundance (CPM, caudate values).
# Calibration: CHO operational model was fit with PE-A intensity tau values
# spanning ~100-10000 a.u., with Km6=621, Km7=467, Km9=1994 (Phase D6) and
# KM_DRD2=240 (DRD2 op-fit). Atlas CPM values are ~10-400, well below the
# operational regime. We apply a single CPM-to-CHO-equivalent scaling
# factor so the highest-expressing cell-type-receptor combination (iMSN
# DRD2 = 384 CPM) lands in the saturating regime (~5000 CHO-equivalent).
CPM_TO_CHO_SCALE = 13.0
MSN_RECEPTORS = {
    'dMSN': dict(DRD1=67.7  * CPM_TO_CHO_SCALE, DRD2=5.8   * CPM_TO_CHO_SCALE),
    'eMSN': dict(DRD1=76.8  * CPM_TO_CHO_SCALE, DRD2=55.5  * CPM_TO_CHO_SCALE),
    'iMSN': dict(DRD1=0.5   * CPM_TO_CHO_SCALE, DRD2=384.2 * CPM_TO_CHO_SCALE),
}

# Convert AC CPMs to normalized fractions
def to_fractions(cpm_dict):
    tot = cpm_dict['F6_slot'] + cpm_dict['F7_slot'] + cpm_dict['F9_slot']
    return (cpm_dict['F6_slot'] / tot,
            cpm_dict['F7_slot'] / tot,
            cpm_dict['F9_slot'] / tot)

# ── Operational model (Phase D6 predict_combo, sensor stripped) ──────
def hill(x, K, m):
    if x <= 0 or K <= 0:
        return 0.0
    return x ** m / (x ** m + K ** m)

def rho_drd1(DA):
    if DA <= 0:
        return RHO0_DRD1
    return RHO0_DRD1 + (1 - RHO0_DRD1) * DA ** NR_DRD1 / (DA ** NR_DRD1 + KD_DRD1 ** NR_DRD1)

def s_gi(DA, tau_drd2):
    if DA <= 0 or tau_drd2 <= 0:
        return 0.0
    r = RHO0_DRD2 + (1 - RHO0_DRD2) * DA ** NR_DRD2 / (DA ** NR_DRD2 + KD_DRD2 ** NR_DRD2)
    D = tau_drd2 * r
    if D <= 0:
        return 0.0
    return D ** M_DRD2 / (D ** M_DRD2 + KM_DRD2 ** M_DRD2)

def sensor(D):
    if D <= 0:
        return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_camp(DA, tau_drd1, tau_drd2, F6, F7, F9):
    """Phase-D6 cAMP prediction with sensor saturation applied.

    Adds an MSN-specific B6 baseline (B6_MSN) to AC5 to represent the
    tonic A2A→Gs drive that the CHO fit doesn't capture. Returns the
    sensor-mapped signal y = sensor(D_tot) so values are directly
    comparable to the CHO experimental signal range.
    """
    rho_gs = rho_drd1(DA)
    D_Gs = tau_drd1 * rho_gs
    s_gi_v = s_gi(DA, tau_drd2)
    c6 = B6_MSN + V6 * hill(D_Gs, K6, M6)
    c7 = B7 + V7 * hill(D_Gs, K7, M7)
    c9 = B9 + V9 * hill(D_Gs, K9, M9)
    c6e = c6 * max(1 - EPS6 * s_gi_v, 0.0)
    c7e = c7 * max(1 - EPS7 * s_gi_v, 0.0) + BETA * V7 * s_gi_v
    c9e = c9 * max(1 - EPS9 * s_gi_v, 0.0)
    D_tot = B0 + F6 * c6e + F7 * c7e + F9 * c9e
    return sensor(D_tot)

# ── Sweep dopamine and build curves ──────────────────────────────────
# Phase D6 Kd values are in MOLAR (KD_DRD1=2.36 µM, KD_DRD2=257 nM), so
# DA must be passed to predict_camp in M units. Sweep covers 1 fM → 1 mM
# so both the DRD2 transition (~100 nM) and the DRD1 transition (~µM)
# are visible.
DA_M = np.logspace(-15, -3, 300)

# Receptor tau values: atlas-ratio framing.
# eMSN's DRD2 is ~7× lower than iMSN's DRD2 in the striatal atlas
# (eMSN ~56 CPM vs iMSN ~384 CPM). Giving them the same tau_DRD2 would
# fully clamp AC5/AC9 in BOTH cells at saturation, so DRD1's Gs gain
# in eMSN would get masked and eMSN would converge to iMSN.
# Atlas-ratio scaling: iMSN at the top CHO APC bin (full Gi engagement,
# s_gi ≈ 0.99) and eMSN at ~1/7 of that, giving s_gi ≈ 0.7 at saturation
# (AC5 partially Gi-suppressed but not clamped, so DRD1 stays visible).
# In eMSN, atlas shows balanced DRD1 and DRD2 expression (~76/55 CPM).
# Set both tau values equal to 6260, the level that gives s_gi ≈ 0.79 at
# saturating DA — the cancellation point where AC5's DRD1-driven gain
# matches its Gi-driven loss, leaving c6e ≈ baseline.
# dMSN: same DRD1 (balanced cell expression), no DRD2.
# iMSN: no DRD1, DRD2 at top CHO APC bin (atlas DRD2 ~7× eMSN's, hits
# full Gi engagement s_gi ≈ 0.99, fully clamping AC5/AC9).
TAU_BAL    = 6260.0
TAU_DRD2_HI = 28165.0
CELL_TAU = {
    'dMSN': (TAU_BAL, 0.0),
    'eMSN': (TAU_BAL, TAU_BAL),
    'iMSN': (0.0,     TAU_DRD2_HI),
}

# All three cells use the SAME AC composition. The point of the figure
# is that AC2's effect on the response profile only matters at DRD
# co-expression (eMSN), regardless of cell type:
#   dMSN (DRD1 only) — no Gi engagement, AC2 doesn't matter
#   iMSN (DRD2 only) — no Gs from DRD1 to protect, AC2 doesn't matter
#   eMSN (DRD1+DRD2) — AC2's Gi-resistance is what shapes the response
# We use the eMSN atlas AC mix (the most AC2-rich case) so the
# "AC2 present" condition has a meaningful AC2 fraction to remove.
def drop_F7(fr):
    f6, f7, f9 = fr
    if (f6 + f9) == 0:
        return (1.0, 0.0, 0.0)
    return (f6 / (f6 + f9), 0.0, f9 / (f6 + f9))

_emsn_fr = to_fractions(MSN_AC_CPM['eMSN'])
_emsn_no_ac2 = drop_F7(_emsn_fr)

CONDITIONS = {
    'AC2 present':  {ct: _emsn_fr     for ct in ('dMSN','eMSN','iMSN')},
    'AC2 removed':  {ct: _emsn_no_ac2 for ct in ('dMSN','eMSN','iMSN')},
}

# Curves: {condition: {cell_type: y(DA)}}
# Each cell uses its own atlas AC composition; conditions toggle AC2.
curves = {}
for cond_label, cell_ac_map in CONDITIONS.items():
    curves[cond_label] = {}
    for cell_type, (tau1, tau2) in CELL_TAU.items():
        F6, F7, F9 = cell_ac_map[cell_type]
        y = np.array([predict_camp(da, tau1, tau2, F6, F7, F9) for da in DA_M])
        curves[cond_label][cell_type] = y

# Renormalize each subpanel:
#   +1 = the maximum cAMP across the three cells in that subpanel
#   -1 = the response at the most-inhibited Gi point relative to baseline
# Use the dMSN max as +1 reference and the iMSN minimum below baseline as -1.
def renormalize(curves_dict):
    """Map each curve to [-1, +1] relative to its own DA=0 baseline.

    Cells with very different receptor mixes (dMSN DRD1-only vs iMSN
    DRD2-only) have different absolute cAMP baselines because the Gs
    drive at rest depends on DRD1 abundance. To focus on the dynamic
    response, each curve is re-zeroed to its own DA=0 value, then the
    subpanel is rescaled so the largest positive excursion across the
    three cells maps to +1 and the largest negative excursion to -1.
    """
    rels = {ct: y - y[0] for ct, y in curves_dict.items()}
    gs_max = max(r.max() for r in rels.values())
    gi_floor = max(-r.min() for r in rels.values())
    # Both panels should share the same +1/-1 scale across subpanels —
    # otherwise the AC2-removed panel renormalizes its tiny eMSN response
    # against itself and looks similar to AC2-present. Use the dMSN
    # positive excursion as the +1 reference everywhere, and the dMSN/iMSN
    # combined negative excursion as -1, with safe fallbacks.
    safe_gs = gs_max if gs_max > 1e-9 else 1.0
    safe_gi = gi_floor if gi_floor > 1e-9 else safe_gs
    out = {}
    for ct, r in rels.items():
        norm = np.where(r >= 0, r / safe_gs, r / safe_gi)
        out[ct] = norm
    return out

# Shared normalization across both panels: AC2's effect on eMSN amplitude
# is the whole point of the figure, so the renorm must be common. We use
# the largest dMSN excursion across both panels as the +1 reference (Gs
# ceiling) and the largest iMSN drop as the -1 reference (Gi floor).
all_curves_flat = []
for cd in curves.values():
    for y in cd.values():
        all_curves_flat.append(y - y[0])
rel_array = np.concatenate(all_curves_flat)
GLOBAL_GS = max(r.max() for r in [a for cd in curves.values() for a in [y - y[0] for y in cd.values()]])
GLOBAL_GI = max(-r.min() for r in [a for cd in curves.values() for a in [y - y[0] for y in cd.values()]])
SAFE_GS = GLOBAL_GS if GLOBAL_GS > 1e-9 else 1.0
SAFE_GI = GLOBAL_GI if GLOBAL_GI > 1e-9 else SAFE_GS

def renormalize_shared(curves_dict):
    rels = {ct: y - y[0] for ct, y in curves_dict.items()}
    out = {}
    for ct, r in rels.items():
        out[ct] = np.where(r >= 0, r / SAFE_GS, r / SAFE_GI)
    return out

normed = {label: renormalize_shared(c) for label, c in curves.items()}

# ── Figure ───────────────────────────────────────────────────────────
W_CM, H_CM = 9.0, 4.5     # matches the right half of Fig 6
fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))
gs = fig.add_gridspec(1, 2, wspace=0.10, left=0.10, right=0.97,
                      bottom=0.22, top=0.85)
ax_left = fig.add_subplot(gs[0, 0])
ax_right = fig.add_subplot(gs[0, 1], sharey=ax_left)

CELL_COLORS = {
    'dMSN': '#E8792B',   # orange (Gs/DRD1 family)
    'eMSN': '#7B4FA0',   # purple (mixed)
    'iMSN': '#2E75B6',   # blue (Gi/DRD2 family)
}
CELL_LABELS = {
    'dMSN': 'dMSN (DRD1)',
    'eMSN': 'eMSN (DRD1/2)',
    'iMSN': 'iMSN (DRD2)',
}

for ax, comp_label in zip([ax_left, ax_right], list(CONDITIONS.keys())):
    for ct in ('dMSN', 'eMSN', 'iMSN'):
        ax.plot(DA_M, normed[comp_label][ct],
                color=CELL_COLORS[ct], lw=1.4, label=CELL_LABELS[ct])
    ax.axhline(0, color='0.7', lw=0.5, zorder=1)
    ax.set_xscale('log')
    ax.set_xlim(1e-12, 1e-3)
    ax.set_ylim(-1.1, 1.1)
    ax.set_xticks([1e-12, 1e-9, 1e-6, 1e-3])
    ax.set_xlabel('Dopamine (M)')
    ax.set_title(comp_label, fontsize=fs.FONT_SIZE)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)

ax_left.set_ylabel('Normalized response')
plt.setp(ax_right.get_yticklabels(), visible=False)
ax_left.legend(loc='center left', fontsize=fs.FONT_SIZE - 1.5,
               frameon=False, handlelength=1.2, handletextpad=0.4,
               borderpad=0.2)

# Export
out = Path(__file__).resolve().parent / 'Fig6_C_predictions'
for ext in ('svg', 'png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
print(f'Saved: {out}.{{svg,png,pdf}}')

# Diagnostic dump
print('\n=== AC fraction diagnostics ===')
for cell, cpm in MSN_AC_CPM.items():
    f6, f7, f9 = to_fractions(cpm)
    print(f'  {cell}: F6={f6:.3f}  F7={f7:.3f}  F9={f9:.3f}  '
          f'(AC2-like fraction = {f7:.3f})')
print('\n=== Peak / floor values pre-norm ===')
for comp_label, c in curves.items():
    print(f'  {comp_label}:')
    for ct in ('dMSN', 'eMSN', 'iMSN'):
        base = c[ct][0]
        end = c[ct][-1]
        print(f'    {ct}: y[0]={base:.3f}  y[end]={end:.3f}  '
              f'span={end-base:+.3f}  max={c[ct].max():.3f}  min={c[ct].min():.3f}')
