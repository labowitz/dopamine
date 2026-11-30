#!/usr/bin/env python3
"""
AC5 GoF consequences across three CHO conditions, using the EXACT model
from Fig 2.6 panel E (`predict_combo`) — Phase D6 with per-AC Km/Vmax/
basal, Gi-sensitivity ε per AC, sensor saturation. All parameters loaded
from your fitted JSON files.

WT  : the predict_combo model unchanged. F6/F7/F9 = qPCR-derived CHO
      fractions (0.634/0.139/0.227). β = 0 (your fit).
GoF : AC6 capacity reclassified to AC7-class (Yen 2024: GoF mutations
      mimic Gβγ-activated, Gαi-insensitive state). F6 → 0, F7 → 0.773.
      Optional: β > 0 to add explicit Gβγ amplification.

Three CHO conditions:
    D1-only : tau_drd2 = 0
    D2-only : tau_drd1 = 0, AC_drive replaced with forskolin baseline
    D1+D2   : full integration at fixed [DA] = 100 µM
"""
import sys, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

HERE = Path(__file__).resolve().parent
THESIS_ROOT = next((_r for _r in [HERE, *HERE.parents] if (_r / ".project_root").exists()), HERE.parent.parent)

DATA = THESIS_ROOT / 'Figure_5' / 'panel_e_combo_predict' / 'data'

# ── Load all fitted parameters (verbatim from panel_E_combo_predict.py) ─────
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
GAMMA_GS = P['gamma']
K_SENS   = P['K_sens']

with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
Y_MAX = SENS['y_max']; N_SENS = SENS['n_sens']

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
BETA_WT = GIFIT['locked_params']['beta']   # 0.0

with open(DATA / 'combo_meta.json') as f:
    META = json.load(f)
PEA_C  = np.asarray(META['pea_centres'])
APC_C  = np.asarray(META['apc_centres'])
PEA_E  = np.asarray(META['pea_edges'])
APC_E  = np.asarray(META['apc_edges'])
ALPHA_SNAP = 3.48
APC_BG = 297.0

# MSN AC composition (CPM-derived from our CellxGene Census extraction).
# Map MSN biology onto the Phase D6 model slots:
#   AC5 (MSN, Gαi-sensitive)        → AC6 slot in Phase D6 (Gαi-sensitive)
#   AC6 (MSN, Gαi-sensitive)        → AC6 slot (lumped with AC5)
#   AC2 (MSN, Gβγ-amplified, Gαi-)  → AC7 slot in Phase D6
#   AC7 (MSN, same class as AC2)    → AC7 slot
#   AC9 (MSN)                       → AC9 slot (same isoform)
# Other ACs (ADCY1, ADCY3 — Ca²⁺-activated, different class) ignored here.
#
# CPM values come from dr_ac_pseudobulk_CPM.csv (caudate values).
CPM = {
    # cell_type: (CPM_AC5, CPM_AC6, CPM_AC2, CPM_AC7, CPM_AC9)
    'dMSN': (729.7,  0.2,  15.1, 1.1, 213.0),
    'iMSN': (763.3,  0.4,   4.4, 1.1, 212.3),
    'eMSN': (691.9, 11.0,  98.0, 0.7, 169.6),
}

def msn_fractions(cell_type, gof=False):
    """Convert MSN CPMs into Phase D6 F6/F7/F9 fractions.
       GoF: AC5 capacity reclassified to AC7-class (loses Gαi sensitivity,
       gains Gβγ-mimicking active state per Yen 2024)."""
    ac5, ac6, ac2, ac7, ac9 = CPM[cell_type]
    if gof:
        # AC5 functionally becomes AC7-class; AC6 still genuinely AC6-class
        # (mutation is in AC5/ADCY5 only).
        f_gi_sensitive = ac6
        f_gbg_class    = ac5 + ac2 + ac7
        f_neutral      = ac9
    else:
        f_gi_sensitive = ac5 + ac6
        f_gbg_class    = ac2 + ac7
        f_neutral      = ac9
    total = f_gi_sensitive + f_gbg_class + f_neutral
    return f_gi_sensitive / total, f_gbg_class / total, f_neutral / total

BETA_WT  = 0.0   # fitted in your CHO data
BETA_GOF = 1.0   # GoF AC5 mimics Gβγ-activated state (Yen 2024)

# Tonic adenosine sets constant baseline through A1 (dMSN, Gi) or A2A (iMSN, Gs)
S_GI_A1_BASELINE = 0.2   # constant Gi from tonic A1 in dMSN
                          # (smaller than iMSN A2A drive: 62% vs 89% expression
                          #  + lower receptor abundance than D2-equivalent)

# Print the F fractions for each condition
for ct in ['dMSN', 'iMSN', 'eMSN']:
    f6w, f7w, f9w = msn_fractions(ct, gof=False)
    f6g, f7g, f9g = msn_fractions(ct, gof=True)
    print(f'{ct} WT : F6={f6w:.3f}, F7={f7w:.3f}, F9={f9w:.3f}')
    print(f'{ct} GoF: F6={f6g:.3f}, F7={f7g:.3f}, F9={f9g:.3f}')

print(f'DRD1: Kd={KD_DRD1:.2e}, n={NR_DRD1:.2f}, rho0={RHO0_DRD1:.4f}')
print(f'DRD2: Kd={KD_DRD2:.2e}, n={NR_DRD2:.2f}, Km={KM_DRD2:.1f}, m={M_DRD2:.2f}')
print(f'EPS6={EPS6:.2f}, EPS7={EPS7:.2f}, EPS9={EPS9:.2f}, '
      f'BETA_WT={BETA_WT}, BETA_GOF={BETA_GOF}')

# ── Model: predict_combo from panel_E_combo_predict.py, exact copy ──────────
def hill(x, K, m):
    if x <= 0 or K <= 0: return 0.0
    return x ** m / (x ** m + K ** m)

def rho(DA, Kd, n, rho0):
    if DA <= 0: return rho0
    return rho0 + (1 - rho0) * DA ** n / (DA ** n + Kd ** n)

def s_gi(DA, tau):
    r = rho(DA, KD_DRD2, NR_DRD2, RHO0_DRD2)
    D = max(tau, 0.0) * r
    if D <= 0 or KM_DRD2 <= 0: return 0.0
    return D ** M_DRD2 / (D ** M_DRD2 + KM_DRD2 ** M_DRD2)

def sensor(D):
    if D <= 0: return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict_combo(DA, tau_drd1, tau_drd2, F6, F7, F9, beta=0.0):
    """Phase D6 combo prediction. Exact replica of panel_E_combo_predict.py."""
    rho_gs = rho(DA, KD_DRD1, NR_DRD1, RHO0_DRD1)
    D_Gs = tau_drd1 * rho_gs
    s_gi_v = s_gi(DA, tau_drd2)
    c6 = B6 + V6 * hill(D_Gs, K6, M6)
    c7 = B7 + V7 * hill(D_Gs, K7, M7)
    c9 = B9 + V9 * hill(D_Gs, K9, M9)
    c6e = c6 * max(1 - EPS6 * s_gi_v, 0.0)
    c7e = c7 * max(1 - EPS7 * s_gi_v, 0.0) + beta * V7 * s_gi_v
    c9e = c9 * max(1 - EPS9 * s_gi_v, 0.0)
    D_tot = B0 + F6 * c6e + F7 * c7e + F9 * c9e
    return sensor(D_tot)

# ── Build grids ──────────────────────────────────────────────────────────────
N_BINS = 30
# Fine grid on the actual data range from META
pe_log_edges  = np.linspace(PEA_E[0], PEA_E[-1], N_BINS + 1)
apc_log_edges = np.linspace(APC_E[0], APC_E[-1], N_BINS + 1)
pe_log_centres  = 0.5 * (pe_log_edges[:-1] + pe_log_edges[1:])
apc_log_centres = 0.5 * (apc_log_edges[:-1] + apc_log_edges[1:])
pea_centres = 10 ** pe_log_centres
apc_centres = 10 ** apc_log_centres
tau_drd1_arr = pea_centres
tau_drd2_arr = np.maximum((apc_centres - APC_BG) * ALPHA_SNAP, 0.0)

CONC_MIX = 1e-7   # 100 nM dopamine for the eMSN mix heatmap
DA_RANGE = np.logspace(-10, -4, N_BINS)

def grid_D1only(F6, F7, F9, beta):
    """dMSN: D1 varies with DA; A1 provides constant tonic Gαi from
       striatal adenosine (symmetric counterpart to A2A in iMSN)."""
    Z = np.zeros((N_BINS, N_BINS))
    for i, da in enumerate(DA_RANGE):
        for j, t1 in enumerate(tau_drd1_arr):
            # D1 → Gs (varies with DA, PE-A)
            rho_gs = rho(da, KD_DRD1, NR_DRD1, RHO0_DRD1)
            D_Gs = t1 * rho_gs
            # A1 → constant Gi from tonic adenosine
            s_gi_v = S_GI_A1_BASELINE
            c6 = B6 + V6 * hill(D_Gs, K6, M6)
            c7 = B7 + V7 * hill(D_Gs, K7, M7)
            c9 = B9 + V9 * hill(D_Gs, K9, M9)
            c6e = c6 * max(1 - EPS6 * s_gi_v, 0.0)
            c7e = c7 * max(1 - EPS7 * s_gi_v, 0.0) + beta * V7 * s_gi_v
            c9e = c9 * max(1 - EPS9 * s_gi_v, 0.0)
            D_tot = B0 + F6 * c6e + F7 * c7e + F9 * c9e
            Z[i, j] = sensor(D_tot)
    return Z, ('log10 DRD1 expression (PE-A)', 'log10 [DA] (M)',
               [pe_log_edges[0], pe_log_edges[-1], -10, -4])

def grid_D2only(F6, F7, F9, beta):
    """iMSN: tau_drd1 = 0; constant A2A/forskolin provides moderate Gαs.
       Use sub-saturating D_Gs so AC7 isn't fully maxed out at baseline —
       this is the regime where Gβγ amplification by D2 is actually visible.
       A2A provides ~10-30% of AC saturation in physiological iMSN."""
    FSK_DRIVE = 200   # moderate Gαs (sub-saturating; A2A-like)
    Z = np.zeros((N_BINS, N_BINS))
    for i, da in enumerate(DA_RANGE):
        for j, t2 in enumerate(tau_drd2_arr):
            s_gi_v = s_gi(da, t2)
            # Override: bypass DRD1 by using FSK_DRIVE directly
            c6 = B6 + V6 * hill(FSK_DRIVE, K6, M6)
            c7 = B7 + V7 * hill(FSK_DRIVE, K7, M7)
            c9 = B9 + V9 * hill(FSK_DRIVE, K9, M9)
            c6e = c6 * max(1 - EPS6 * s_gi_v, 0.0)
            c7e = c7 * max(1 - EPS7 * s_gi_v, 0.0) + beta * V7 * s_gi_v
            c9e = c9 * max(1 - EPS9 * s_gi_v, 0.0)
            D_tot = B0 + F6 * c6e + F7 * c7e + F9 * c9e
            Z[i, j] = sensor(D_tot)
    return Z, ('log10 DRD2 expression (APC-A)',
               'log10 [DA] (M)\n(+ forskolin saturating Gαs)',
               [apc_log_edges[0], apc_log_edges[-1], -10, -4])

def grid_mix(F6, F7, F9, beta):
    Z = np.zeros((N_BINS, N_BINS))
    for i, t2 in enumerate(tau_drd2_arr):
        for j, t1 in enumerate(tau_drd1_arr):
            Z[i, j] = predict_combo(CONC_MIX, t1, t2, F6, F7, F9, beta)
    return Z, ('log10 DRD1 expression (PE-A)',
               'log10 DRD2 expression (APC-A)\n([DA] = 100 nM)',
               [pe_log_edges[0], pe_log_edges[-1],
                apc_log_edges[0], apc_log_edges[-1]])

print('Computing per-cell-type grids with appropriate axes...')
panels = {}
# dMSN: titrate D1 × DA, no D2 (D1-dominant cell)
# iMSN: titrate D2 × DA, A2A/forskolin provides Gαs (D2-dominant cell)
# eMSN: 2D D1 × D2 at saturating DA (co-expressing cell)
for ct in ['dMSN', 'iMSN', 'eMSN']:
    f6w, f7w, f9w = msn_fractions(ct, gof=False)
    f6g, f7g, f9g = msn_fractions(ct, gof=True)
    if ct == 'dMSN':
        panels[(ct, 'WT')]  = grid_D1only(f6w, f7w, f9w, BETA_WT)
        panels[(ct, 'GoF')] = grid_D1only(f6g, f7g, f9g, BETA_GOF)
    elif ct == 'iMSN':
        panels[(ct, 'WT')]  = grid_D2only(f6w, f7w, f9w, BETA_WT)
        panels[(ct, 'GoF')] = grid_D2only(f6g, f7g, f9g, BETA_GOF)
    else:  # eMSN
        panels[(ct, 'WT')]  = grid_mix(f6w, f7w, f9w, BETA_WT)
        panels[(ct, 'GoF')] = grid_mix(f6g, f7g, f9g, BETA_GOF)
for k, (Z, *_) in panels.items():
    print(f'  {k}: min={Z.min():.3f}, max={Z.max():.3f}')

# ── Figure ───────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(12, 13))
gs = fig.add_gridspec(3, 3, width_ratios=[1, 1, 0.05],
                       wspace=0.28, hspace=0.34,
                       left=0.16, right=0.93, top=0.91, bottom=0.06)

ROW_NAME = {
    'dMSN': 'dMSN\n(canonical D1-MSN)',
    'iMSN': 'iMSN\n(canonical D2-MSN)',
    'eMSN': 'eMSN\n(eccentric / hybrid)',
}
COND_TITLE = {'WT': 'Wild type', 'GoF': 'AC5 GoF mutation\n(AC5 → AC7-class)'}

axes = {(r, c): fig.add_subplot(gs[r, c]) for r in range(3) for c in range(3)}

for r, row in enumerate(['dMSN', 'iMSN', 'eMSN']):
    for c, cond in enumerate(['WT', 'GoF']):
        ax = axes[(r, c)]
        Z, (xlab, ylab, extent) = panels[(row, cond)]
        v_panel = float(Z.max())
        v_min   = float(Z.min())
        # Per-panel scale so each panel shows its own gradient (sensor
        # saturation compresses GoF magnitudes; the max-cAMP annotation
        # carries the absolute scale)
        norm = Normalize(vmin=v_min, vmax=v_panel)
        im = ax.imshow(Z, origin='lower', aspect='auto', cmap='viridis',
                       norm=norm, extent=extent, interpolation='nearest')
        if r == 0:
            ax.set_title(COND_TITLE[cond], fontsize=12, pad=8)
        ax.set_xlabel(xlab, fontsize=9.5)
        if c == 0:
            ax.set_ylabel(ylab, fontsize=9.5)
        ax.tick_params(labelsize=8.5)
        ax.text(0.03, 0.97, f'cAMP {v_min:.2f} – {v_panel:.2f}',
                transform=ax.transAxes, fontsize=9.5, fontweight='bold',
                verticalalignment='top', horizontalalignment='left',
                color='white',
                bbox=dict(boxstyle='round,pad=0.35', facecolor='#222',
                          edgecolor='none', alpha=0.7))
        bbox = ax.get_position()
        cax = fig.add_axes([bbox.x1 + 0.005, bbox.y0,
                             0.010, bbox.height])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap='viridis'),
                          cax=cax)
        cb.ax.tick_params(labelsize=7)
        cb.set_label('cAMP (a.u.)', fontsize=8)
    axes[(r, 2)].axis('off')
    bbox = axes[(r, 0)].get_position()
    fig.text(0.025, (bbox.y0 + bbox.y1) / 2, ROW_NAME[row],
             ha='left', va='center', fontsize=14, fontweight='bold')

fig.suptitle('AC5 GoF consequences across MSN cell types\n'
             'Phase D6 model with MSN-specific AC compositions',
             fontsize=12.5, y=0.97)

out = HERE / 'ac5_gof_heatmaps_100nM.png'
fig.savefig(out, dpi=200, bbox_inches='tight')
fig.savefig(out.with_suffix('.svg'), bbox_inches='tight')
print(f'Saved {out}')
