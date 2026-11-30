#!/usr/bin/env python3
"""
Figure 3 v3: Combinatorial Receptor Signaling — Fig2c-style preprocessing

Changes from v2:
  - REPORTER_BG (siGNAS 0-DA low-PE-A biosensor floor) replaces INST_BG=3.41
    (which equalled the PBS-basal ~3.454 and manufactured an artifactual
    sharp transition in the low-APC strip at 100 uM DA — see
    Figure_3/diagnostics/combo_sharp_transition_diagnostic.png)
  - PE-A threshold raised from 50 -> 120 (match Fig2c pe_a_thresh=120)
  - min_cells per (PE,APC,DA) bin raised from 10 -> 100 (match Fig2c)
  - Per-APC-row sensor-saturation truncation on vehicle (DA=0),
    vehicle_ceiling_frac=0.55 (match Fig2c)
  - Histogram-fixed contamination is applied in the forward model as
    y_obs = (1-fc)*y_model + fc*CONTAM_RESPONSE with
    CONTAM_RESPONSE = (median(ctrl_ratio) - REPORTER_BG)/DENOM
    (previously effectively 0 because INST_BG subtraction zeroed PBS cells)
  - Otherwise identical to v2: same DRD1 Fig2c params, DRD2 Fig2b params,
    new-batch only (Feb 27, Mar 8, Mar 27 siNT), bleedthrough correction,
    three-AC layer, cooperativity model.
"""
import sys, os, json, re, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def _first_existing(*cands):
    """Resolve a path across both the bundled and the repository layout.

    The bundle ships `src/` and `DataGated_npy/` inside this figure's folder; in
    the working repository they live at `_shared/src` and the repo root. Added
    19 Nov 2026 so this script runs unmodified in either.
    """
    for c in cands:
        if c.exists():
            return c
    return cands[0]

SRC  = _first_existing(ROOT / 'src',
                       ROOT.parent / '_shared' / 'src')
DATA = _first_existing(ROOT / 'DataGated_npy',
                       ROOT.parent.parent.parent / 'DataGated_npy',
                       ROOT.parent.parent / 'DataGated_npy')
PARAMS = ROOT / 'params'
FIGDIR = Path(__file__).resolve().parent / 'figures'
FIGDIR.mkdir(exist_ok=True)

sys.path.insert(0, str(SRC))

from combo_model import (
    receptor_occupancy, transducer, single_pathway,
    _gi_fractional_inhibition, Y0_BASAL,
)
import three_ac_layer as _tal
from three_ac_layer import (
    model_baseline, model_A_differential_eps,
    model_C_competition, model_B_equal_competition, model_D_composition,
    derive_epsilon6,
    compute_model_grids, _D_gs,
)

# ─── qPCR AC fractions (Apr 6-7, 2026) ───
# Previous (RNA-seq TPM): 0.492 / 0.359 / 0.149
# qPCR matches the functional model fit (0.631 / 0.240 / 0.129) far better
# than RNA-seq does — use qPCR as the primary constraint.
#
# CORRECTED 24 Nov 2026. This block previously carried 0.634 / 0.139 / 0.227,
# labelled "qPCR pooled WT+siGNAS (n=8)". Those numbers are not reproducible from
# any record: docs/MODEL_PARAMETERS.txt gives WT as 65.6/11.3/23.1 (n=7, Runs
# 1,2,4,5,6,7) and siGNAS as 60.9/10.3/28.8, and no pooling of the two yields
# 63.4/13.9/22.7. MODEL_PARAMETERS.txt line 115 prescribes F6=0.656, F7=0.113,
# F9=0.231 for modeling, which is also what Fig. 5A reports and what both
# Fig4_combo_integration.py and fig4_model_selection.py set before this file
# overwrote them by execution order.
F_AC6_QPCR = 0.656
F_AC7_QPCR = 0.113
F_AC9_QPCR = 0.231
_tal.F_AC6 = F_AC6_QPCR
_tal.F_AC7 = F_AC7_QPCR
_tal.F_AC9 = F_AC9_QPCR
F_AC6, F_AC7, F_AC9 = F_AC6_QPCR, F_AC7_QPCR, F_AC9_QPCR
print(f"[qPCR AC fractions in use] F6={F_AC6:.3f} F7={F_AC7:.3f} F9={F_AC9:.3f}")
from figure_style import (
    apply_style, cm_to_inch, FULL_WIDTH_CM, save_panel,
    COLOR_GS, COLOR_GI, FONT_SIZE,
)

apply_style()

# ══════════════════════════════════════════════════════════════════
# 1. PARAMETERS
# ══════════════════════════════════════════════════════════════════

# Fig2c DRD1 baseline (new batch)
with open(PARAMS / 'Fig2c_DRD1_params.json') as f:
    fig2c_d1 = json.load(f)
p_gs_raw = fig2c_d1['baseline']['params']
p_gs = {k: float(v['value']) if isinstance(v, dict) else float(v)
        for k, v in p_gs_raw.items()
        if not k.startswith('cf_') and k != 'Gpool'}

# Fig2b DRD2 (pooled, with correct Kd)
with open(PARAMS / 'Fig2b_fitted_params.json') as f:
    fig2b = json.load(f)
p_gi_raw = fig2b['DRD2']['params']
p_gi = {k: float(v['value']) if isinstance(v, dict) else float(v)
        for k, v in p_gi_raw.items()
        if not k.startswith('cf_') and k != 'Gpool'}

eps_fsk, eps6 = derive_epsilon6(p_gi)
print(f"DRD1 (Gs, Fig2c new-batch): Kd={p_gs['Kd']*1e6:.3f} µM, n={p_gs['n']:.2f}, "
      f"Km={p_gs['Km']:.1f}, m={p_gs['m']:.2f}, A={p_gs['A']:.3f}, y0={p_gs['y0']:.3f}")
print(f"DRD2 (Gi, Fig2b): Kd={p_gi['Kd']*1e6:.3f} µM, n={p_gi['n']:.2f}, "
      f"Km={p_gi['Km']:.1f}, m={p_gi['m']:.2f}, A={p_gi['A']:.3f}, y0={p_gi['y0']:.3f}")
print(f"ε_fsk = {eps_fsk:.3f}, ε6 = {eps6:.3f}")
print(f"AC fracs: F6={F_AC6:.3f}, F7={F_AC7:.3f}, F9={F_AC9:.3f}")

# ══════════════════════════════════════════════════════════════════
# 2. LOAD DATA — NEW BATCH ONLY
# ══════════════════════════════════════════════════════════════════

CHANNEL_MAP = {
    'FL1-A': 'Citrine', 'FL7-A': 'KO525',
    'FL10-A': 'PE-A', 'FL3-A': 'APC-A',
}
# Fig2c-aligned gating
PEA_THRESH = 120.0           # was 50; match Fig2c pe_a_thresh
APC_THRESH = 50.0            # unchanged — no corresponding APC threshold in Fig2c
CIT_GATE, KO_GATE = 1.0, 1.0 # sensor-positive gate (qc.load_and_gate default)
PEA_MAX = 4310.0
APC_BG = 297.0
ALPHA_SNAP = 3.48
# PE/APC bins: fit on full 9×6 grid (match the original v2 fit);
# display crops the top 2 PE columns (mostly sensor-saturated) purely for aesthetics.
N_PE, N_APC = 9, 6
N_PE_DISPLAY = 7             # cosmetic: drop the last 2 (mostly white) columns in main figure
MIN_CELLS_PER_BIN = 100      # was 10; match Fig2c bin_cells min_cells
VEHICLE_CEILING_FRAC = 0.55  # match Fig2c sensor-saturation truncation

# Bleedthrough from cross-staining (Jan's notebook)
K_APC_TO_PE = 0.0508   # SNAP leaks into HALO channel (5.08%)
K_PE_TO_APC = 0.0      # effectively zero

# Normalization
FSK_CEILING = 20.74
BATCH_CUTOFF = 20260214

# REPORTER_BG will be measured from siGNAS 0-DA low-PE-A cells below
# (mirrors Fig2c — the biosensor floor, NOT the autofluorescence floor).
REPORTER_BG = None  # set in reporter-floor measurement block
DENOM       = None
CONTAM_RESPONSE = None  # (median(ctrl_ratio) - REPORTER_BG)/DENOM

def load_file(fp):
    arr = np.load(fp, allow_pickle=True)
    return {name: arr[raw] for raw, name in CHANNEL_MAP.items()}

def parse_conc(fp):
    m = re.search(r'dopamine_([0-9e.\-]+)_', os.path.basename(fp))
    return float(m.group(1)) if m else 0.0

def file_date(fp):
    m = re.search(r'(\d{8})', os.path.basename(fp))
    return int(m.group(1)) if m else 0

def is_new_batch(fp):
    return file_date(fp) >= BATCH_CUTOFF

# ─────────────────────────────────────────────────────────────────
# REPORTER FLOOR from siGNAS 0-DA low-PE-A cells (match Fig2c)
# ─────────────────────────────────────────────────────────────────
SIGNAS_DIR = DATA / 'HALO-DRD1__dopamine__siGNAS'
SIGNAS_NEW_DATES = ['20260227', '20260324', '20260327', '20260402']
_REPORTER_PEA_THRESH = 660.0  # Fig2c default for "low-PE-A"
_REPORTER_MIN_CELLS  = 50

def _measure_reporter_floor():
    bg_by_date = {}
    for fp in sorted(glob.glob(str(SIGNAS_DIR / '*.npy'))):
        fname = os.path.basename(fp)
        if 'siGNAS-2ul' not in fname:
            continue
        if '_dopamine_0_' not in fname:
            continue
        dm = re.search(r'(\d{8})\.npy$', fname)
        if not dm or dm.group(1) not in SIGNAS_NEW_DATES:
            continue
        try:
            d = load_file(fp)
        except Exception:
            continue
        cit, ko = d['Citrine'], d['KO525']
        pe = d['PE-A']  # no bleedthrough-correct needed for siGNAS — pure SNAP/HALO separation
        mask = (cit > CIT_GATE) & (ko > KO_GATE)
        if mask.sum() == 0:
            continue
        ratio = cit[mask] / ko[mask]
        pe_m = pe[mask]
        low = pe_m < _REPORTER_PEA_THRESH
        if low.sum() >= _REPORTER_MIN_CELLS:
            bg_by_date.setdefault(dm.group(1), []).append(
                float(np.median(ratio[low]))
            )
    per_date = {d: float(np.mean(v)) for d, v in bg_by_date.items()}
    globl = float(np.mean(list(per_date.values()))) if per_date else float('nan')
    return per_date, globl

_bg_per_date, REPORTER_BG = _measure_reporter_floor()
DENOM = FSK_CEILING - REPORTER_BG
print("\nReporter floor (siGNAS 0-DA, low PE-A < 660):")
for d in sorted(_bg_per_date):
    print(f"  {d}: {_bg_per_date[d]:.4f}")
print(f"  Global mean: {REPORTER_BG:.4f}")
print(f"  DENOM = FSK_CEILING - REPORTER_BG = {FSK_CEILING:.2f} - {REPORTER_BG:.4f} = {DENOM:.2f}")

# Collect from baseline + siNT
combo_dirs = [
    DATA / 'HALO-DRD1+SNAP-DRD2__dopamine__baseline',
    DATA / 'HALO-DRD1+SNAP-DRD2__dopamine__baseline-siNT',
]
all_files = []
for d in combo_dirs:
    all_files.extend(sorted(glob.glob(str(d / '*.npy'))))

# Filter to new batch only
new_batch_files = [fp for fp in all_files if is_new_batch(fp)]
print(f"\nTotal files found: {len(all_files)}")
print(f"New-batch files kept: {len(new_batch_files)}")

# Print dates
dates_used = sorted(set(file_date(fp) for fp in new_batch_files))
for d in dates_used:
    n = sum(1 for fp in new_batch_files if file_date(fp) == d)
    src = 'siNT' if any('siNT' in fp for fp in new_batch_files if file_date(fp) == d) else \
          'lowD1' if any('lowD1' in fp for fp in new_batch_files if file_date(fp) == d) else 'baseline'
    print(f"  {d}: {n} files ({src})")

# Group by concentration
file_groups = defaultdict(list)
for fp in new_batch_files:
    file_groups[parse_conc(fp)].append(fp)
concs = sorted(file_groups.keys())
print(f"Concentrations: {concs}")

# ══════════════════════════════════════════════════════════════════
# 3. BLEEDTHROUGH CORRECTION + BINNING
# ══════════════════════════════════════════════════════════════════

def correct_bleedthrough(pe, apc):
    """Apply spectral compensation."""
    pe_corr = pe - K_APC_TO_PE * apc
    apc_corr = apc - K_PE_TO_APC * pe  # effectively no change
    return np.maximum(pe_corr, 0), np.maximum(apc_corr, 0)

# Pool all new-batch data to define bins
all_pe, all_apc = [], []
for fp in new_batch_files:
    d = load_file(fp)
    pe_c, apc_c = correct_bleedthrough(d['PE-A'], d['APC-A'])
    all_pe.append(pe_c)
    all_apc.append(apc_c)
all_pe = np.concatenate(all_pe)
all_apc = np.concatenate(all_apc)
# PE-A threshold is now Fig2c-style 120; APC threshold unchanged at 50.
mask = (all_pe > PEA_THRESH) & (all_pe <= PEA_MAX) & (all_apc > APC_THRESH)
pea_edges = np.linspace(*np.percentile(np.log10(all_pe[mask]), [2.5, 97.5]), N_PE + 1)
apc_edges = np.linspace(*np.percentile(np.log10(all_apc[mask]), [2.5, 97.5]), N_APC + 1)
pea_centres = 10 ** (0.5 * (pea_edges[:-1] + pea_edges[1:]))
apc_centres = 10 ** (0.5 * (apc_edges[:-1] + apc_edges[1:]))
pea_edges_lin = 10 ** pea_edges
print(f"\nPE-A bin centres (bleedthrough-corrected, PEA>{PEA_THRESH:.0f}): {[f'{x:.0f}' for x in pea_centres]}")
print(f"APC-A bin centres: {[f'{x:.0f}' for x in apc_centres]}")

# Contamination — Fig2c-style histogram-ratio PE-A overlap, plus CONTAM_RESPONSE
ctrl_dir = DATA / 'control__PBS'
ctrl_files = sorted(glob.glob(str(ctrl_dir / '*.npy')))
ctrl_median_ratios = []
if ctrl_files:
    ctrl_pe = []
    for fp in ctrl_files:
        arr = np.load(fp, allow_pickle=True)
        if 'FL10-A' in arr.dtype.names and 'FL3-A' in arr.dtype.names:
            pe_c, _ = correct_bleedthrough(arr['FL10-A'], arr['FL3-A'])
            ctrl_pe.append(pe_c[pe_c > 1.0])
        # Gated Cit/KO ratio for CONTAM_RESPONSE
        if 'FL1-A' in arr.dtype.names and 'FL7-A' in arr.dtype.names:
            cit, ko = arr['FL1-A'], arr['FL7-A']
            g = (cit > CIT_GATE) & (ko > KO_GATE)
            if g.sum() > 0:
                ctrl_median_ratios.append(float(np.median(cit[g] / ko[g])))
    ctrl_pool = np.concatenate(ctrl_pe) if ctrl_pe else np.array([])
    combo_pe_pool = all_pe[all_pe > 1.0]
    # Bin edges start at the new PEA_THRESH; pad a synthetic low-PE bin at [1, PEA_THRESH]
    # to anchor alpha calibration (matching Fig2c's low-bin rescaling).
    anchor_edges = np.concatenate([[1.0], pea_edges_lin])
    nc = np.histogram(ctrl_pool, bins=anchor_edges)[0].astype(float)
    cc = np.histogram(combo_pe_pool, bins=anchor_edges)[0].astype(float)
    nf = nc / max(nc.sum(), 1)
    cf = cc / max(cc.sum(), 1)
    # alpha from the anchor low-PE bin (< PEA_THRESH) where combo population
    # is essentially all contamination.
    alpha_c = float(cf[0] / nf[0]) if nf[0] > 0 else 1.0
    f_contam = np.array([
        min(alpha_c * nf[i+1] / cf[i+1], 1.0) if cf[i+1] > 0 else 0.0
        for i in range(N_PE)
    ])
    CONTAM_RESPONSE = float(np.mean(
        [(r - REPORTER_BG) / DENOM for r in ctrl_median_ratios]
    )) if ctrl_median_ratios else 0.0
else:
    f_contam = np.zeros(N_PE)
    CONTAM_RESPONSE = 0.0
print(f"alpha_c: {alpha_c:.3f}")
print(f"f_contam: {[f'{x:.3f}' for x in f_contam]}")
print(f"CONTAM_RESPONSE (PBS median - REPORTER_BG / DENOM): {CONTAM_RESPONSE:.4f}")

# Build heatmaps with reporter-floor normalization (Fig2c-style)
def compute_hm(file_paths):
    all_p, all_a, all_r = [], [], []
    for fp in file_paths:
        d = load_file(fp)
        pe_raw, apc_raw = d['PE-A'], d['APC-A']
        pe, apc = correct_bleedthrough(pe_raw, apc_raw)
        cit, ko = d['Citrine'], d['KO525']
        g = ((pe > PEA_THRESH) & (apc > APC_THRESH) &
             (ko > KO_GATE) & (cit > CIT_GATE) & (pe <= PEA_MAX))
        ratio = cit[g] / ko[g]
        y_norm = (ratio - REPORTER_BG) / DENOM
        all_p.append(np.log10(np.maximum(pe[g], 1)))
        all_a.append(np.log10(np.maximum(apc[g], 1)))
        all_r.append(y_norm)
    p = np.concatenate(all_p)
    a = np.concatenate(all_a)
    r = np.concatenate(all_r)
    hm = np.full((N_APC, N_PE), np.nan)
    cnt = np.zeros((N_APC, N_PE), dtype=int)
    for i in range(N_APC):
        for j in range(N_PE):
            m = ((p >= pea_edges[j]) & (p < pea_edges[j+1]) &
                 (a >= apc_edges[i]) & (a < apc_edges[i+1]))
            cnt[i, j] = int(m.sum())
            if m.sum() >= MIN_CELLS_PER_BIN:
                hm[i, j] = np.median(r[m])
    return hm, cnt

hm_data_raw = []
hm_counts   = []
for c in concs:
    hm_, cnt_ = compute_hm(file_groups[c])
    hm_data_raw.append(hm_)
    hm_counts.append(cnt_)

print(f"\nHeatmaps computed for {len(concs)} concentrations (min_cells={MIN_CELLS_PER_BIN})")
for ci, c in enumerate(concs):
    valid = np.sum(np.isfinite(hm_data_raw[ci]))
    print(f"  [{c:.0e}]: {valid}/{N_APC*N_PE} valid cells")

# ─────────────────────────────────────────────────────────────────
# Per-APC-row sensor-saturation truncation on vehicle (DA=0)
# Drops (apc_i, pe_j) cells where vehicle raw ratio > VEHICLE_CEILING_FRAC * FSK_CEILING
# i.e. the sensor is saturating at that expression level even with no DA.
# ─────────────────────────────────────────────────────────────────
veh_idx = next((k for k, c in enumerate(concs) if c == 0), None)
trunc_mask = np.ones((N_APC, N_PE), dtype=bool)
if veh_idx is not None:
    veh = hm_data_raw[veh_idx]
    for i in range(N_APC):
        for j in range(N_PE):
            y = veh[i, j]
            if not np.isfinite(y):
                trunc_mask[i, j] = False
                continue
            raw_ratio = y * DENOM + REPORTER_BG
            if raw_ratio >= VEHICLE_CEILING_FRAC * FSK_CEILING:
                trunc_mask[i, j] = False

n_trunc = int((~trunc_mask).sum())
print(f"Sensor-saturation truncation ({VEHICLE_CEILING_FRAC:.0%} of FSK): "
      f"{n_trunc}/{N_APC*N_PE} (APC,PE) cells dropped from all DA")

# Apply truncation mask to all concentrations
hm_data = []
for ci in range(len(concs)):
    m = hm_data_raw[ci].copy()
    m[~trunc_mask] = np.nan
    hm_data.append(m)

for ci, c in enumerate(concs):
    valid = np.sum(np.isfinite(hm_data[ci]))
    print(f"  [{c:.0e}]: {valid}/{N_APC*N_PE} valid cells after truncation")

# ══════════════════════════════════════════════════════════════════
# 4. EXPRESSION-DEPENDENT COOPERATIVITY MODEL
# ══════════════════════════════════════════════════════════════════

def model_cooperativity(conc, tau_gs, tau_gi, params_gs, params_gi, gamma):
    """
    Expression-dependent heterodimer cooperativity.

    Dimerization is bimolecular on the membrane:
      f_dimer ∝ τ_Gs × τ_Gi  (mass action)

    The synergy requires both receptors to be agonist-occupied:
      y = y_singleAC × (1 + γ × D_Gs × D_Gi)

    where D = τ × ρ (active receptor count, pre-transducer).

    γ absorbs the dimer Kd: γ_effective = γ_intrinsic / K_dimer
    """
    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    eps = _gi_fractional_inhibition(params_gi)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)
    y_base = AC_drive * (1.0 - eps * S_gi)

    D_gs = _D_gs(conc, tau_gs, params_gs)
    rho_gi = receptor_occupancy(conc, Kd=params_gi['Kd'],
                                n=params_gi.get('n', 1.0),
                                rho0=params_gi.get('rho0', 0.0))
    D_gi = np.asarray(tau_gi, float) * rho_gi

    return np.maximum(y_base * (1.0 + gamma * D_gs * D_gi), 0.0)

# ─────────────────────────────────────────────────────────────────
# Three-AC full model — qPCR fractions + per-isoform cAMP AMPLIFICATION
# gains on AC7 and AC9 (no Gi sensitivity on AC7/9 — only AC6).
#
# Rationale (user, Apr 9):
#   AC7 and AC9 may produce less cAMP per unit Gs drive than AC6
#   (they are weaker amplifiers), while still being strictly Gs-only.
#   Only AC6 carries Gi sensitivity (via κ-competition, same as model C).
#
# Params:
#   κ    — Gs-Gi competition strength at AC6
#   g7   — relative cAMP amplification of AC7 per unit Gs drive
#   g9   — relative cAMP amplification of AC9 per unit Gs drive
#   g6   — derived: F6·g6 + F7·g7 + F9·g9 = 1 (preserves Fig2c
#          single-receptor fit at the no-DRD2 limit)
#   eps6 — rescaled to eps_fsk / (F6·g6) so the total Gi sensitivity
#          at κ=0 still matches eps_fsk observed in single-pathway.
# ─────────────────────────────────────────────────────────────────
def model_F_variable_gain(conc, tau_gs, tau_gi, params_gs, params_gi,
                            kappa, g7, g9):
    eps_fsk, _ = derive_epsilon6(params_gi)
    g6 = (1.0 - F_AC7 * g7 - F_AC9 * g9) / F_AC6
    g6 = max(g6, 1e-6)
    eps6 = eps_fsk / (F_AC6 * g6)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    D_gs = _D_gs(conc, tau_gs, params_gs)
    AC_drive = np.maximum(Y0_BASAL + params_gs['A'] * S_gs, 0.0)

    # AC6: Gs-Gi competition via κ (like model C)
    S_gi_eff = S_gi / (1.0 + kappa * D_gs)
    y6 = np.maximum(AC_drive * (1.0 - eps6 * S_gi_eff), 0.0)
    # AC7, AC9: Gs-only, just scaled by their own gain
    return F_AC6 * g6 * y6 + F_AC7 * g7 * AC_drive + F_AC9 * g9 * AC_drive

# ══════════════════════════════════════════════════════════════════
# 5. FIT ALL MODELS
# ══════════════════════════════════════════════════════════════════

from scipy.optimize import minimize_scalar

def compute_rms(model_fn, *model_args):
    resid = []
    for ci, conc in enumerate(concs):
        ca = np.array([conc])
        for i in range(N_APC):
            tau_gi = max((apc_centres[i] - APC_BG) * ALPHA_SNAP, 0.0)
            for j in range(N_PE):
                obs = hm_data[ci][i, j]
                if not np.isfinite(obs):
                    continue
                tau_gs = pea_centres[j]
                y = model_fn(ca, tau_gs, tau_gi, p_gs, p_gi, *model_args)[0]
                fc = f_contam[j]
                y_obs_pred = (1.0 - fc) * y + fc * CONTAM_RESPONSE
                resid.append(obs - y_obs_pred)
    return np.array(resid)

n_valid = sum(
    1 for ci in range(len(concs))
    for i in range(N_APC) for j in range(N_PE)
    if np.isfinite(hm_data[ci][i, j])
)
all_obs = np.concatenate([hm[np.isfinite(hm)].ravel() for hm in hm_data])
ss_total = np.sum((all_obs - np.mean(all_obs))**2)

def stats(resid, k):
    ss = np.sum(resid**2)
    rms = np.sqrt(np.mean(resid**2))
    r2 = 1 - ss / ss_total
    ll = -n_valid/2 * np.log(ss / n_valid)
    aic = 2*k - 2*ll
    bic = k*np.log(n_valid) - 2*ll
    return rms, r2, aic, bic

print(f"\nTotal valid data points: {n_valid}")

# Model 0: Single-AC (0 params)
res0 = compute_rms(model_baseline)
rms0, r2_0, aic0, bic0 = stats(res0, 0)
print(f"\nSingle-AC (0 params): RMS={rms0:.4f}, R²={r2_0:.4f}")

# Model B: Three-AC equal competition (0 params)
resB = compute_rms(model_B_equal_competition)
rmsB, r2_B, aicB, bicB = stats(resB, 0)
print(f"Three-AC equal comp (0 params): RMS={rmsB:.4f}, R²={r2_B:.4f} ({(1-rmsB/rms0)*100:+.1f}%)")

# Model A: Three-AC diff ε (0 params)
resA = compute_rms(model_A_differential_eps)
rmsA, r2_A, aicA, bicA = stats(resA, 0)
print(f"Three-AC diff ε (0 params): RMS={rmsA:.4f}, R²={r2_A:.4f} ({(1-rmsA/rms0)*100:+.1f}%)")

# Fit cooperativity (1 param γ)
def rms_gamma(log_g):
    r = compute_rms(model_cooperativity, 10**log_g)
    return np.sqrt(np.mean(r**2))

lg_grid = np.linspace(-10, -3, 80)
rms_g_vals = [rms_gamma(lg) for lg in lg_grid]
best_lg = lg_grid[np.argmin(rms_g_vals)]
res_g = minimize_scalar(rms_gamma, bounds=(best_lg-1, best_lg+1), method='bounded')
gamma_fit = 10**res_g.x
resG = compute_rms(model_cooperativity, gamma_fit)
rmsG, r2_G, aicG, bicG = stats(resG, 1)
print(f"Cooperativity γ={gamma_fit:.2e} (1 param): RMS={rmsG:.4f}, R²={r2_G:.4f} ({(1-rmsG/rms0)*100:+.1f}%)")

# Fit Model C: κ competition (1 param)
# Wider bounds than v2 — κ was pinning at the upper bound.
def rms_kappa(log_k):
    r = compute_rms(model_C_competition, 10**log_k)
    return np.sqrt(np.mean(r**2))

lk_grid = np.linspace(-8, 14, 240)
rms_k_vals = [rms_kappa(lk) for lk in lk_grid]
best_lk = lk_grid[np.argmin(rms_k_vals)]
res_k = minimize_scalar(rms_kappa,
                         bounds=(max(best_lk - 1.5, -8), min(best_lk + 1.5, 14)),
                         method='bounded')
kappa_fit = 10**res_k.x
resK = compute_rms(model_C_competition, kappa_fit)
rmsK, r2_K, aicK, bicK = stats(resK, 1)
print(f"Three-AC κ={kappa_fit:.4g} (1 param): RMS={rmsK:.4f}, R²={r2_K:.4f} ({(1-rmsK/rms0)*100:+.1f}%)")

# Fit Model F: variable AC7/AC9 cAMP amplification gains (3 params: κ, g7, g9)
# AC7 and AC9 are still strictly Gs-only — they just amplify cAMP with a
# different per-isoform gain than AC6. g6 is derived from the preservation
# constraint F6·g6 + F7·g7 + F9·g9 = 1.
#
# Note: at κ → ∞, model F degenerates to AC_drive regardless of (g7, g9),
# because F6·g6 + F7·g7 + F9·g9 = 1 by construction. So to explore finite-κ
# regions we must seed with a finite κ and do a coarse grid search first.
from scipy.optimize import minimize

def _rms_model_F(x):
    log_k, g7, g9 = x
    kappa = 10 ** log_k
    g7c = float(np.clip(g7, 0.0, 5.0))
    g9c = float(np.clip(g9, 0.0, 5.0))
    g6_check = (1.0 - F_AC7*g7c - F_AC9*g9c) / F_AC6
    if g6_check <= 0.05:
        return 1e6
    r = compute_rms(model_F_variable_gain, kappa, g7c, g9c)
    return float(np.sqrt(np.mean(r**2)))

# Coarse grid search over finite-κ region + gain variations
print("  model F coarse grid search...")
lk_F_grid = np.linspace(-2, 8, 11)
g_F_grid  = np.linspace(0.2, 2.0, 7)
best_rms = 1e6
best_x0  = None
for lk in lk_F_grid:
    for g7 in g_F_grid:
        for g9 in g_F_grid:
            rms = _rms_model_F([lk, g7, g9])
            if rms < best_rms:
                best_rms = rms
                best_x0 = [lk, g7, g9]
print(f"  grid best: log_k={best_x0[0]:.2f}, g7={best_x0[1]:.2f}, g9={best_x0[2]:.2f} -> RMS={best_rms:.4f}")

# Also consider the model-C κ=∞ seed — if that's better, NM will stay there.
if rms_kappa(np.log10(kappa_fit)) < best_rms:
    best_x0 = [np.log10(kappa_fit), 1.0, 1.0]

# Local refinement with wider initial simplex so NM actually explores
init_simplex = np.array([
    best_x0,
    [best_x0[0] + 1.0, best_x0[1],       best_x0[2]],
    [best_x0[0],       best_x0[1] + 0.3, best_x0[2]],
    [best_x0[0],       best_x0[1],       best_x0[2] + 0.3],
])
resF_opt = minimize(_rms_model_F, best_x0,
                     method='Nelder-Mead',
                     options={'xatol': 1e-4, 'fatol': 1e-5, 'maxiter': 1500,
                              'initial_simplex': init_simplex})
kF_log, g7_fit, g9_fit = resF_opt.x
kappa_F_fit = float(10 ** kF_log)
g7_fit = float(np.clip(g7_fit, 0.0, 5.0))
g9_fit = float(np.clip(g9_fit, 0.0, 5.0))
g6_fit = float((1.0 - F_AC7*g7_fit - F_AC9*g9_fit) / F_AC6)
resF = compute_rms(model_F_variable_gain, kappa_F_fit, g7_fit, g9_fit)
rmsF, r2_F, aicF, bicF = stats(resF, 3)
print(f"Three-AC variable-gain (F) κ={kappa_F_fit:.3g}, "
      f"g6={g6_fit:.3f}, g7={g7_fit:.3f}, g9={g9_fit:.3f} "
      f"(3 params): RMS={rmsF:.4f}, R²={r2_F:.4f} ({(1-rmsF/rms0)*100:+.1f}%)")

# ── Model D: cyclase composition, CORRECTED panel D (19 Nov 2026) ──
# Replaces Model C/F for the figure. Zero free parameters. See
# model_D_composition in three_ac_layer.py for why C and F were composition-
# independent by construction.
resD = compute_rms(model_D_composition)
rmsD, r2_D, aicD, bicD = stats(resD, 0)
print(f"Three-AC composition (D, 0 params): RMS={rmsD:.4f}, R²={r2_D:.4f} "
      f"({(1-rmsD/rms0)*100:+.1f}%)")

# Print comparison table
print(f"\n{'='*80}")
print(f"{'Model':<35s} {'k':>2s} {'RMS':>8s} {'R²':>8s} {'AIC':>10s} {'ΔAIC':>8s}")
print(f"{'-'*80}")
aic_min = min(aic0, aicB, aicA, aicG, aicK, aicF, aicD)
for name, k, rms, r2, aic in [
    ('Single-AC', 0, rms0, r2_0, aic0),
    ('Three-AC diff ε (A)', 0, rmsA, r2_A, aicA),
    ('Three-AC equal comp (B)', 0, rmsB, r2_B, aicB),
    ('Cooperativity (γ, expr-dep)', 1, rmsG, r2_G, aicG),
    ('Three-AC competition (C, κ)', 1, rmsK, r2_K, aicK),
    ('Three-AC variable-gain (F, κ+g7+g9)', 3, rmsF, r2_F, aicF),
    ('Three-AC composition (D) [FIGURE]', 0, rmsD, r2_D, aicD),
]:
    print(f"{name:<35s} {k:>2d} {rms:>8.4f} {r2:>8.4f} {aic:>10.1f} {aic-aic_min:>8.1f}")

# ══════════════════════════════════════════════════════════════════
# 6. COMPUTE MODEL GRIDS
# ══════════════════════════════════════════════════════════════════

print("\nComputing model grids...")
grids_single = compute_model_grids(model_baseline, concs, pea_centres, apc_centres,
                                    f_contam, p_gs, p_gi, APC_BG, ALPHA_SNAP)
grids_eqcomp = compute_model_grids(model_B_equal_competition, concs, pea_centres, apc_centres,
                                    f_contam, p_gs, p_gi, APC_BG, ALPHA_SNAP)
grids_kcomp = compute_model_grids(model_C_competition, concs, pea_centres, apc_centres,
                                   f_contam, p_gs, p_gi, APC_BG, ALPHA_SNAP, kappa_fit)
grids_coop = compute_model_grids(model_cooperativity, concs, pea_centres, apc_centres,
                                  f_contam, p_gs, p_gi, APC_BG, ALPHA_SNAP, gamma_fit)
# Corrected panel D (19 Nov 2026): cyclase composition, zero free parameters.
# Replaces grids_kcomp, which was exactly composition-independent. See
# model_D_composition in _shared/src/three_ac_layer.py.
grids_dcomp = compute_model_grids(model_D_composition, concs, pea_centres, apc_centres,
                                   f_contam, p_gs, p_gi, APC_BG, ALPHA_SNAP)
grids_fcomp = compute_model_grids(model_F_variable_gain, concs, pea_centres, apc_centres,
                                   f_contam, p_gs, p_gi, APC_BG, ALPHA_SNAP,
                                   kappa_F_fit, g7_fit, g9_fit)

# compute_model_grids only applies (1-fc)*y. Add fc*CONTAM_RESPONSE so the
# displayed grids match the same data space as hm_data (Fig2c forward model).
#
# NOTE: residuals (data − model) need the model on the SAME coarse
# bin-centre grid and must respect trunc_mask so that data-NaN cells are
# matched by NaN in the residual. The MAIN-ROW display uses a separate
# smooth fine grid (computed below) and is not truncated — models can
# predict everywhere, so the last column should be coloured in the model
# rows regardless of sensor saturation in the data.
def _add_contam_coarse(grids, apply_trunc=True):
    out = []
    for g in grids:
        g2 = g.copy()
        for j in range(N_PE):
            g2[:, j] = g2[:, j] + f_contam[j] * CONTAM_RESPONSE
        if apply_trunc:
            g2[~trunc_mask] = np.nan
        out.append(g2)
    return out

# Coarse versions (for residual computation — must align with hm_data NaNs)
grids_single_coarse = _add_contam_coarse(grids_single, apply_trunc=True)
grids_eqcomp_coarse = _add_contam_coarse(grids_eqcomp, apply_trunc=True)
grids_kcomp_coarse  = _add_contam_coarse(grids_kcomp,  apply_trunc=True)
grids_coop_coarse   = _add_contam_coarse(grids_coop,   apply_trunc=True)
grids_dcomp_coarse  = _add_contam_coarse(grids_dcomp,  apply_trunc=True)
grids_fcomp_coarse  = _add_contam_coarse(grids_fcomp,  apply_trunc=True)

# Residuals (coarse, for the right column)
resid_single = [d - m for d, m in zip(hm_data, grids_single_coarse)]
resid_coop   = [d - m for d, m in zip(hm_data, grids_coop_coarse)]
resid_kcomp  = [d - m for d, m in zip(hm_data, grids_kcomp_coarse)]
resid_dcomp  = [d - m for d, m in zip(hm_data, grids_dcomp_coarse)]
resid_fcomp  = [d - m for d, m in zip(hm_data, grids_fcomp_coarse)]

# Model display grids — same binned resolution as data, but WITHOUT the
# sensor-saturation truncation (the model can predict everywhere; the
# last column should be coloured in the model rows).
grids_single_display = _add_contam_coarse(grids_single, apply_trunc=False)
grids_coop_display   = _add_contam_coarse(grids_coop,   apply_trunc=False)
grids_kcomp_display  = _add_contam_coarse(grids_kcomp,  apply_trunc=False)
grids_fcomp_display  = _add_contam_coarse(grids_fcomp,  apply_trunc=False)
grids_dcomp_display  = _add_contam_coarse(grids_dcomp,  apply_trunc=False)

# Select 2 concentrations: 100 nM, 100 µM  (1000× span)
target_concs = [1e-7, 1e-4]
ci_sel = []
for tc in target_concs:
    dists = [abs(np.log10(max(c, 1e-15)) - np.log10(tc)) for c in concs]
    ci_sel.append(int(np.argmin(dists)))
# The residual column uses the high-concentration index
ci_resid = ci_sel[-1]

def conc_label(c):
    if c == 0: return '0'
    elif c < 1e-6: return f'{c*1e9:.0f} nM'
    elif c < 1e-3: return f'{c*1e6:.0f} µM'
    else: return f'{c*1e3:.0f} mM'

print(f"Selected: {[conc_label(concs[ci]) for ci in ci_sel]}, residual at {conc_label(concs[ci_resid])}")

# ══════════════════════════════════════════════════════════════════
# 7. COLOUR SCALES
# ══════════════════════════════════════════════════════════════════

all_data_vals = np.concatenate([hm[np.isfinite(hm)].ravel() for hm in hm_data])
vmin_d, vmax_d = np.percentile(all_data_vals, [2, 98])

all_resid = np.concatenate([r[np.isfinite(r)].ravel()
                             for r in resid_single + resid_coop + resid_dcomp])
rmax = np.nanpercentile(np.abs(all_resid), 98)

pea_tick = [f'{x:.0f}' for x in pea_centres]
apc_tick = [f'{x:.0f}' for x in apc_centres]

# ══════════════════════════════════════════════════════════════════
# 8. SCHEMATICS (programmatic pathway diagrams)
# ══════════════════════════════════════════════════════════════════

from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

C_GS = '#E8792B'  # orange = Gs
C_GI = '#2E75B6'  # blue = Gi

def draw_box(ax, xy, w, h, text, color='white', ec='black', fontsize=6, fw='bold'):
    box = FancyBboxPatch(xy, w, h, boxstyle="round,pad=0.03", fc=color, ec=ec, lw=0.8)
    ax.add_patch(box)
    ax.text(xy[0]+w/2, xy[1]+h/2, text, ha='center', va='center',
            fontsize=fontsize, fontweight=fw, color='black')

def draw_arrow(ax, xy1, xy2, color='black', style='->', lw=1.0):
    ax.annotate('', xy=xy2, xytext=xy1,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw))

def schematic_single_ac(ax):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
    # DRD1 -> Gs
    draw_box(ax, (0.02, 0.7), 0.2, 0.12, 'DRD1', color='#FFE0C0', ec=C_GS)
    draw_box(ax, (0.35, 0.7), 0.12, 0.12, 'Gₛ', color='#FFE0C0', ec=C_GS)
    draw_arrow(ax, (0.22, 0.76), (0.35, 0.76), color=C_GS)
    # DRD2 -> Gi
    draw_box(ax, (0.02, 0.18), 0.2, 0.12, 'DRD2', color='#C0D8F0', ec=C_GI)
    draw_box(ax, (0.35, 0.18), 0.12, 0.12, 'Gᵢ', color='#C0D8F0', ec=C_GI)
    draw_arrow(ax, (0.22, 0.24), (0.35, 0.24), color=C_GI)
    # AC (single pool)
    draw_box(ax, (0.55, 0.40), 0.18, 0.20, 'AC\n(single\npool)', color='#E8E8E8', ec='black')
    draw_arrow(ax, (0.47, 0.76), (0.55, 0.58), color=C_GS, lw=1.2)
    draw_arrow(ax, (0.47, 0.24), (0.55, 0.42), color=C_GI, lw=1.2)
    # cAMP
    draw_box(ax, (0.80, 0.44), 0.17, 0.12, 'cAMP', color='white', ec='black')
    draw_arrow(ax, (0.73, 0.50), (0.80, 0.50))
    # Labels
    ax.text(0.50, 0.68, '+', fontsize=10, color=C_GS, fontweight='bold', ha='center')
    ax.text(0.50, 0.33, '−', fontsize=12, color=C_GI, fontweight='bold', ha='center')
    ax.text(0.50, 0.03, f'ε_fsk = {eps_fsk:.2f}', fontsize=5.5, ha='center', color='gray')

def schematic_cooperativity(ax):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
    # DRD1 and DRD2 as heterodimer
    draw_box(ax, (0.02, 0.55), 0.18, 0.12, 'DRD1', color='#FFE0C0', ec=C_GS, fontsize=5.5)
    draw_box(ax, (0.02, 0.30), 0.18, 0.12, 'DRD2', color='#C0D8F0', ec=C_GI, fontsize=5.5)
    # Dimer bracket
    ax.plot([0.21, 0.24, 0.24, 0.21], [0.66, 0.66, 0.31, 0.31],
            color='#8B008B', lw=1.5, solid_capstyle='round')
    ax.text(0.26, 0.48, 'dimer', fontsize=4.5, color='#8B008B',
            ha='left', va='center', style='italic', rotation=90)
    # Gs / Gi
    draw_box(ax, (0.32, 0.68), 0.10, 0.10, 'Gₛ', color='#FFE0C0', ec=C_GS, fontsize=5.5)
    draw_box(ax, (0.32, 0.18), 0.10, 0.10, 'Gᵢ', color='#C0D8F0', ec=C_GI, fontsize=5.5)
    draw_arrow(ax, (0.20, 0.61), (0.32, 0.73), color=C_GS)
    draw_arrow(ax, (0.20, 0.36), (0.32, 0.24), color=C_GI)
    # AC (single pool)
    draw_box(ax, (0.55, 0.38), 0.18, 0.20, 'AC\n(single\npool)', color='#E8E8E8', ec='black')
    draw_arrow(ax, (0.42, 0.73), (0.55, 0.56), color=C_GS, lw=1.2)
    draw_arrow(ax, (0.42, 0.23), (0.55, 0.40), color=C_GI, lw=1.2)
    # Synergy arrow from dimer to AC
    draw_arrow(ax, (0.24, 0.48), (0.55, 0.48), color='#8B008B', lw=1.0, style='->')
    ax.text(0.40, 0.51, 'γ·D_Gs·D_Gi', fontsize=4, color='#8B008B',
            ha='center', va='bottom', style='italic')
    # cAMP
    draw_box(ax, (0.80, 0.42), 0.17, 0.12, 'cAMP', color='white', ec='black', fontsize=5.5)
    draw_arrow(ax, (0.73, 0.48), (0.80, 0.48))
    ax.text(0.50, 0.65, '+', fontsize=10, color=C_GS, fontweight='bold', ha='center')
    ax.text(0.50, 0.30, '−', fontsize=12, color=C_GI, fontweight='bold', ha='center')
    ax.text(0.50, 0.03, f'γ = {gamma_fit:.2e}', fontsize=5, ha='center', color='gray')

def schematic_three_ac_kappa(ax):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
    # Same as eq but with kappa annotation
    draw_box(ax, (0.02, 0.75), 0.18, 0.10, 'DRD1', color='#FFE0C0', ec=C_GS, fontsize=5.5)
    draw_box(ax, (0.30, 0.75), 0.10, 0.10, 'Gₛ', color='#FFE0C0', ec=C_GS, fontsize=5.5)
    draw_arrow(ax, (0.20, 0.80), (0.30, 0.80), color=C_GS)
    draw_box(ax, (0.02, 0.10), 0.18, 0.10, 'DRD2', color='#C0D8F0', ec=C_GI, fontsize=5.5)
    draw_box(ax, (0.30, 0.10), 0.10, 0.10, 'Gᵢ', color='#C0D8F0', ec=C_GI, fontsize=5.5)
    draw_arrow(ax, (0.20, 0.15), (0.30, 0.15), color=C_GI)
    draw_box(ax, (0.52, 0.68), 0.18, 0.10, f'AC7\n{F_AC7:.0%}', color='#FFE0C0', ec=C_GS, fontsize=5)
    draw_box(ax, (0.52, 0.48), 0.18, 0.10, f'AC9\n{F_AC9:.0%}', color='#FFE0C0', ec=C_GS, fontsize=5)
    draw_box(ax, (0.52, 0.25), 0.18, 0.10, f'AC6\n{F_AC6:.0%}', color='#FFDDC0', ec='#AA4400', fontsize=5)
    draw_arrow(ax, (0.40, 0.80), (0.52, 0.74), color=C_GS, lw=0.8)
    draw_arrow(ax, (0.40, 0.80), (0.52, 0.54), color=C_GS, lw=0.8)
    draw_arrow(ax, (0.40, 0.80), (0.52, 0.32), color=C_GS, lw=0.8)
    draw_arrow(ax, (0.40, 0.15), (0.52, 0.28), color=C_GI, lw=1.0)
    # Gs also competes at AC6
    draw_arrow(ax, (0.40, 0.77), (0.52, 0.32), color=C_GS, lw=0.6, style='->')
    draw_box(ax, (0.80, 0.48), 0.17, 0.10, 'cAMP', color='white', ec='black', fontsize=5.5)
    draw_arrow(ax, (0.70, 0.54), (0.80, 0.54))
    ax.text(0.45, 0.15, '−', fontsize=10, color=C_GI, fontweight='bold', ha='center')
    ax.text(0.50, 0.03, f'Gₛ competes\nat AC6 (κ)', fontsize=4.5,
            ha='center', color='#2E75B6', style='italic')
    ax.text(0.50, -0.06, f'κ = {kappa_fit:.4f}', fontsize=5, ha='center', color='gray')

# ══════════════════════════════════════════════════════════════════
# 9. MAIN FIGURE — 4 rows × 3 cols (tight layout, punchy row titles)
# ══════════════════════════════════════════════════════════════════

print("\n--- Generating main figure ---")

from matplotlib.gridspec import GridSpec
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

# Paper style (Arial 7pt everywhere — match Figure 2)
FS      = FONT_SIZE       # 7
FS_ROW  = FONT_SIZE + 1   # 8 — row title
FS_COL  = FONT_SIZE       # 7 — column title ([DA]=...)

# Crop display to N_PE_DISPLAY columns (visual only — fit used full N_PE)
_crop = slice(0, N_PE_DISPLAY)
pea_centres_disp = pea_centres[_crop]

# Tick value formatters
def _fmt_tick(x):
    if x >= 1000:
        return f'{x/1000:.1f}k'
    return f'{x:.0f}'

pea_tick_vals = [pea_centres_disp[0], pea_centres_disp[-1]]
apc_tick_vals = [apc_centres[0], apc_centres[-1]]

# Figure canvas
fig = plt.figure(figsize=(cm_to_inch(15.5), cm_to_inch(19)),
                 constrained_layout=True)
fig.get_layout_engine().set(w_pad=0.02, h_pad=0.04,
                            wspace=0.05, hspace=0.22)

gs = GridSpec(4, 3, figure=fig,
              width_ratios=[1, 1, 1],
              height_ratios=[1, 1, 1, 1])

# 4 model rows — variable-gain (model F) is the headline AC row.
hm_rows = [
    ('data',      hm_data,                None,         'Measured data',                               None),
    ('single',    grids_single_display,   resid_single, 'Simple additive model',                       r2_0),
    ('coop',      grids_coop_display,     resid_coop,   'Cooperativity (receptor heterodimerization)', r2_G),
    ('accomp',    grids_dcomp_display,    resid_dcomp,  'Adenylyl cyclase composition',                r2_D),
]

im_data_ref = None
im_resid_ref = None
ax0_list = []   # col-0 axes

def _setup_row_ticks(ax, is_last, show_y_label=True):
    # Use bin-index coordinates (consistent with plain imshow, no extent).
    # The grid is (N_APC, N_PE_DISPLAY) after cropping.
    if show_y_label:
        ax.set_ylabel('SNAP-DRD2\nexpression', fontsize=FS, color=COLOR_GI, labelpad=3)
        ax.set_yticks([0, N_APC - 1])
        ax.set_yticklabels([_fmt_tick(apc_tick_vals[0]), _fmt_tick(apc_tick_vals[1])],
                           fontsize=FS)
    else:
        ax.set_yticks([])
    if is_last:
        ax.set_xticks([0, N_PE_DISPLAY - 1])
        ax.set_xticklabels([_fmt_tick(pea_tick_vals[0]), _fmt_tick(pea_tick_vals[1])],
                           fontsize=FS)
        ax.set_xlabel('HALO-DRD1\nexpression', fontsize=FS, color=COLOR_GS, labelpad=2)
    else:
        ax.set_xticks([])

for ri, (kind, main_grids, resid_grids, row_label, r2_val) in enumerate(hm_rows):
    is_last = (ri == 3)

    # Col 0: 100 nM — crop to displayed PE columns
    ax0 = fig.add_subplot(gs[ri, 0])
    ax0_list.append(ax0)
    mat0 = main_grids[ci_sel[0]][:, _crop]
    im0 = ax0.imshow(mat0, aspect='auto', origin='lower',
                     vmin=vmin_d, vmax=vmax_d, cmap='viridis',
                     interpolation='nearest')
    if ri == 0:
        im_data_ref = im0
    _setup_row_ticks(ax0, is_last, show_y_label=True)

    # Col 1: 100 µM
    ax1 = fig.add_subplot(gs[ri, 1])
    mat1 = main_grids[ci_sel[1]][:, _crop]
    ax1.imshow(mat1, aspect='auto', origin='lower',
               vmin=vmin_d, vmax=vmax_d, cmap='viridis',
               interpolation='nearest')
    _setup_row_ticks(ax1, is_last, show_y_label=False)
    ax1.set_title(row_label, fontsize=FS_ROW, fontweight='bold',
                  loc='center', pad=16 if ri == 0 else 5)

    if ri == 0:
        ax0.text(0.5, 1.03, f'[DA] = {conc_label(concs[ci_sel[0]])}',
                 transform=ax0.transAxes, fontsize=FS_COL,
                 ha='center', va='bottom')
        ax1.text(0.5, 1.03, f'[DA] = {conc_label(concs[ci_sel[1]])}',
                 transform=ax1.transAxes, fontsize=FS_COL,
                 ha='center', va='bottom')

    # Col 2: residual (coarse binned) at high conc — data row holds colorbars
    ax2 = fig.add_subplot(gs[ri, 2])
    if ri == 0:
        ax2.axis('off')
        ax2.text(0.5, 1.03, f'Residual @ {conc_label(concs[ci_resid])}',
                 transform=ax2.transAxes, fontsize=FS_COL,
                 ha='center', va='bottom')
    else:
        rmat = resid_grids[ci_resid][:, _crop]
        im_r = ax2.imshow(rmat, aspect='auto', origin='lower',
                          vmin=-rmax, vmax=rmax, cmap='RdBu_r',
                          interpolation='nearest')
        if im_resid_ref is None:
            im_resid_ref = im_r
        _setup_row_ticks(ax2, is_last, show_y_label=False)

    # R² annotation on col-0 (in axes-fraction coords, offset slightly from
    # the top-left corner to avoid clipping)
    if r2_val is not None:
        ax0.text(0.05, 0.93, f'R² = {r2_val:.3f}',
                 fontsize=FS, color='white',
                 transform=ax0.transAxes,
                 va='top', ha='left', fontweight='bold')

# ── Colorbars inside data-row residual space ──
ax_cb_host = fig.axes[2]  # row 0, col 2

cb_ax_d = inset_axes(ax_cb_host, width="14%", height="75%",
                     loc='center left', borderpad=1.6)
cb_d = fig.colorbar(im_data_ref, cax=cb_ax_d)
cb_d.set_label('Norm. cAMP', fontsize=FS)
cb_ax_d.tick_params(labelsize=FS)

if im_resid_ref is not None:
    cb_ax_r = inset_axes(ax_cb_host, width="14%", height="75%",
                         loc='center right', borderpad=1.6)
    cb_r = fig.colorbar(im_resid_ref, cax=cb_ax_r)
    cb_r.set_label('Residual', fontsize=FS)
    cb_ax_r.tick_params(labelsize=FS)

out = FIGDIR / 'fig3_v3_main'
save_panel(fig, str(out), formats=('svg', 'png'))
print(f"  Saved: {out}.svg/.png")

# ══════════════════════════════════════════════════════════════════
# 10. SAVE RESULTS JSON
# ══════════════════════════════════════════════════════════════════

results = {
    'data': {
        'n_files': len(new_batch_files),
        'dates': [str(d) for d in dates_used],
        'n_concentrations': len(concs),
        'concentrations': concs,
        'n_valid_points': int(n_valid),
        'batch': 'new only (post-Feb 14)',
        'bleedthrough_correction': {'k_APC_to_PE': K_APC_TO_PE, 'k_PE_to_APC': K_PE_TO_APC},
        'preprocessing': 'fig2c-style (REPORTER_BG, pe_a_thresh=120, '
                         'min_cells=100, vehicle_ceiling=0.55, '
                         'histogram-fixed contam with CONTAM_RESPONSE)',
        'REPORTER_BG': float(REPORTER_BG),
        'DENOM': float(DENOM),
        'CONTAM_RESPONSE': float(CONTAM_RESPONSE),
        'f_contam': [float(x) for x in f_contam],
        'n_cells_truncated_apc_pe': int((~trunc_mask).sum()),
    },
    'params_source': {
        'DRD1': 'Fig2c baseline (new batch)',
        'DRD2': 'Fig2b (pooled, Kd=2.57e-7)',
    },
    'params_gs': p_gs,
    'params_gi': p_gi,
    'eps_fsk': float(eps_fsk),
    'eps6': float(eps6),
    'AC_fractions': {'F6': float(F_AC6), 'F7': float(F_AC7), 'F9': float(F_AC9),
                     'source': 'qPCR Apr 6-7 2026 (pooled WT+siGNAS, n=8)'},
    'models': {
        'single_AC':         {'k': 0, 'rms': float(rms0), 'r2': float(r2_0), 'aic': float(aic0)},
        'three_AC_diff_eps': {'k': 0, 'rms': float(rmsA), 'r2': float(r2_A), 'aic': float(aicA)},
        'three_AC_eq_comp':  {'k': 0, 'rms': float(rmsB), 'r2': float(r2_B), 'aic': float(aicB)},
        'cooperativity':     {'k': 1, 'gamma': float(gamma_fit),
                              'rms': float(rmsG), 'r2': float(r2_G), 'aic': float(aicG)},
        # The model that ships as panel D. Zero free parameters. Added to this record on
        # 21 Nov 2026: the panel was swapped to it earlier but the serialised results still
        # carried only three_AC_kappa, so the deposited json recorded a retired model and
        # omitted the one in the figure.
        'three_AC_composition': {'k': 0, 'rms': float(rmsD), 'r2': float(r2_D),
                                 'aic': float(aicD),
                                 'note': 'panel D as published; y = AC_drive*(1 - F_AC6*eps_fsk*S_Gi)'},
        # RETIRED. Kept for provenance only: eps6 = eps_fsk/F6 makes F6*eps6 identically
        # eps_fsk, so with F6+F7+F9 = 1 the cyclase fractions cancel exactly and this model
        # reduces to a one-parameter rescaling. Do not quote.
        'three_AC_kappa':    {'k': 1, 'kappa': float(kappa_fit), 'retired': True,
                              'rms': float(rmsK), 'r2': float(r2_K), 'aic': float(aicK)},
        'three_AC_variable_gain': {'k': 3,
                              'kappa': float(kappa_F_fit),
                              'g6':    float(g6_fit),
                              'g7':    float(g7_fit),
                              'g9':    float(g9_fit),
                              'rms':   float(rmsF),
                              'r2':    float(r2_F),
                              'aic':   float(aicF)},
    },
}
with open(FIGDIR / 'fig3_v3_results.json', 'w') as f:
    json.dump(results, f, indent=2)

print(f"\nResults saved to {FIGDIR / 'fig3_v3_results.json'}")
print("\n" + "="*60)
print("FIGURE 3 v3 COMPLETE (Fig2c-style preprocessing)")
print("="*60)
