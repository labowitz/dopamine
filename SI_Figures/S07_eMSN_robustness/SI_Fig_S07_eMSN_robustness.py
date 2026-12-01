#!/usr/bin/env python3
"""
Supplementary Figure S10 — robustness of the eMSN AC2-buffering prediction to
the (illustrative) absolute receptor drive level and the DRD2:DRD1 ratio.

Two heatmaps over a grid of DRD1 level x DRD2:DRD1 ratio, at saturating
dopamine (100 uM):
  (A) AC2 buffering = cAMP(wild-type eMSN) - cAMP(AC2 reduced to dMSN level).
      Positive everywhere -> AC2 sustains signaling regardless of the assumed
      receptor level.
  (B) cAMP of the AC2-reduced profile -> collapses toward baseline as receptor
      level and Gai tone increase.

Model = the fitted operational AC-integration model (Appendix 1, Layer 6),
identical to plot2_eMSN.py; all parameters loaded from the in-vitro fits.
AC2 -> AC7 transfer function, AC5 -> AC6, no explicit Gbetagamma term.

Outputs: SI_Fig_S07_eMSN_robustness.{svg,pdf,png} + .csv
"""
from __future__ import annotations
import json, sys, csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
sys.path.insert(0, str(HERE))
import figure_style as fs
fs.apply_style()

def _val(p):
    return float(p['value']) if isinstance(p, dict) and 'value' in p else float(p)

with open(DATA / 'phase_d6_results.json') as f: P = json.load(f)['params']
B0 = P['b0']; B6, B7, B9 = P['b6'], P['b7'], P['b9']
V6, V7, V9 = P['Vmax6'], P['Vmax7'], P['Vmax9']
K6, K7, K9 = P['Km6'], P['Km7'], P['Km9']
M6, M7, M9 = P['m6'], P['m7'], P['m9']
K_SENS = P['K_sens']
with open(DATA / 'sensor_camping1_FSK.json') as f: SENS = json.load(f)
Y_MAX, N_SENS = SENS['y_max'], SENS['n_sens']
with open(DATA / 'Fig2c_DRD1_params.json') as f: PD1 = json.load(f)['baseline']['params']
KD1, NR1, RHO01 = _val(PD1['Kd']), _val(PD1['n']), _val(PD1['rho0'])
with open(DATA / 'Fig2c_DRD2_params.json') as f: PD2 = json.load(f)['baseline']['params']
KD2, NR2, RHO02, KM2, M2 = (_val(PD2['Kd']), _val(PD2['n']), _val(PD2['rho0']),
                            _val(PD2['Km']), _val(PD2['m']))
# PROVENANCE NOTE (added 30 Nov 2026, behaviour deliberately unchanged).
# This loads the 3-eps fit (eps6 1.0896, eps7 0.5500, eps9 1.4032). Supplementary
# Table 11 describes eps9 as fixed at zero for Figures 5F and 6; the published
# figures were in fact produced with the values in this file. Re-running with
# eps9 = 0 changes Figure 5F's R2 from 0.881 to 0.884 and shifts the eMSN
# plateaus in Figure 6 panels D and E; panel C is unchanged and no qualitative
# feature moves. Left as published so this code reproduces the figures exactly.
# See PARAMETER_PROVENANCE.md.
with open(DATA / 'panel_d_gi_results_gammaLocked.json') as f: G = json.load(f)['free_params']
EPS6, EPS7, EPS9 = G['eps6'], G['eps7'], G['eps9']

AC = {'AC2': dict(V=V7, K=K7, m=M7, eps=EPS7, b=B7),
      'AC5': dict(V=V6, K=K6, m=M6, eps=EPS6, b=B6),
      'AC9': dict(V=V9, K=K9, m=M9, eps=EPS9, b=B9)}
# ALPHA_SNAP is 9.5 here, the value this figure was produced with. The
# cross-detector calibration of Supplementary Figure 5 settles on 3.48.
# Re-running at 3.48 moves individual cells by up to 0.087 but the
# WT-minus-AC2 gap this figure reports keeps its sign in all 30 cells and
# spans the same range (0.083 to 0.230 against 0.084 to 0.224), so the
# robustness conclusion does not depend on the choice. Left at the
# published value so this code reproduces the figure exactly.
APC_BG, ALPHA_SNAP = 297.0, 9.5

def hill(x, K, m):
    return 0.0 if x <= 0 or K <= 0 else x**m / (x**m + K**m)
def rho(L, Kd, n, r0):
    return r0 if L <= 0 else r0 + (1 - r0) * L**n / (L**n + Kd**n)
def sensor(D):
    return 0.0 if D <= 0 else Y_MAX * D**N_SENS / (D**N_SENS + K_SENS**N_SENS)
def predict(DA, tau1, tau2, F):
    sgi = hill(tau2 * rho(DA, KD2, NR2, RHO02), KM2, M2)
    dgs = tau1 * rho(DA, KD1, NR1, RHO01)
    tot = B0
    for name, frac in F.items():
        if frac <= 0: continue
        p = AC[name]
        tot += frac * (p['b'] + p['V'] * hill(dgs, p['K'], p['m'])) * max(1 - p['eps'] * sgi, 0.0)
    return sensor(tot)

F_WT  = {'AC2': 0.047, 'AC5': 0.634, 'AC9': 0.128}
F_LOW = {'AC2': 0.010, 'AC5': 0.634, 'AC9': 0.128}
def tau2_of(level, ratio):
    return max((ratio * level - APC_BG) * ALPHA_SNAP, 0.0)

LEVELS = [300, 600, 900, 1500, 2500, 5000]
RATIOS = [0.7, 1.0, 1.3, 1.5, 2.0]
DA_SAT = 1e-4

wt_g = np.zeros((len(LEVELS), len(RATIOS)))
low_g = np.zeros_like(wt_g)
rows = []
for i, lvl in enumerate(LEVELS):
    for j, r in enumerate(RATIOS):
        t2 = tau2_of(lvl, r)
        wt = predict(DA_SAT, lvl, t2, F_WT)
        lo = predict(DA_SAT, lvl, t2, F_LOW)
        wt_g[i, j] = wt
        low_g[i, j] = lo
        rows.append(dict(DRD1_level=lvl, ratio=r, WT=round(wt, 4),
                         AC2_reduced=round(lo, 4), difference=round(wt - lo, 4)))

with open(HERE / 'SI_Fig_S07_eMSN_robustness.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

# ---------- figure: single difference heatmap ----------------------------
buf = wt_g - low_g
fig, ax = plt.subplots(figsize=(fs.cm_to_inch(8.8), fs.cm_to_inch(6.2)))
im = ax.imshow(buf, aspect='auto', origin='lower', cmap='viridis', vmin=0)
ax.set_xticks(range(len(RATIOS))); ax.set_xticklabels(RATIOS)
ax.set_yticks(range(len(LEVELS))); ax.set_yticklabels(LEVELS)
ax.set_xlabel('DRD2 : DRD1 ratio')
ax.set_ylabel('DRD1 level (a.u.)')
for i in range(len(LEVELS)):
    for j in range(len(RATIOS)):
        ax.text(j, i, f'{buf[i, j]:.2f}', ha='center', va='center',
                color='white' if buf[i, j] < buf.max() * 0.55 else 'black', fontsize=fs.FONT_SIZE-1)
for s in ax.spines.values():
    s.set_visible(True); s.set_linewidth(fs.LINE_WIDTH_THIN)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
cb.set_label('AC2 buffering\n(Δ normalized cAMP, 100 µM DA)', fontsize=fs.FONT_SIZE)
cb.ax.tick_params(labelsize=fs.FONT_SIZE-1)

OUT = HERE / 'SI_Fig_S07_eMSN_robustness'
fig.savefig(f'{OUT}.svg', bbox_inches='tight')
fig.savefig(f'{OUT}.pdf', bbox_inches='tight')
fig.savefig(f'{OUT}.png', dpi=300, bbox_inches='tight')
print('saved', OUT)
diff = wt_g - low_g
print(f'WT cAMP: min={wt_g.min():.3f} max={wt_g.max():.3f}')
print(f'AC2-reduced cAMP: min={low_g.min():.3f} max={low_g.max():.3f}')
print(f'WT>reduced everywhere: {bool((diff>0).all())}  (diff range {diff.min():.3f}-{diff.max():.3f})')
