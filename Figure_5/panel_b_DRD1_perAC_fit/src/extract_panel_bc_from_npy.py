#!/usr/bin/env python3
"""
extract_panel_bc_from_npy.py — self-contained DRD1+siAC extraction.

Reproduces the panel_4b_drd1.npz cache (Fig 2_4 normalization recipe) from
DataGated_npy/HALO-DRD1__dopamine__{baseline-siNT,siAC-knockdown}/, so the
panel notebooks no longer depend on an externally-generated cache.

Pipeline (same as Fig 2_4d_DRD2_PTX.py for DRD1 reference, the source of
truth for what panel_4b_drd1.npz contains):

  1. Bin edges from baseline-siNT (anchor)
  2. Reporter floor measured per-batch from siGNAS 0-DA wells at low PE-A
     (Fig 2_4 recipe; matches v2 cache REPORTER_BG ≈ 0.96)
  3. FSK_CEILING = 20.74 (locked from Fig 3 v3)
  4. y_norm = (Cit/KO − reporter_bg(date)) / (FSK_CEILING − reporter_bg(date))
     → preserves constitutive activity (NO per-bin vehicle subtraction)
  5. NO drift correction (DRD1 has no FSK; the per-row drift recipe doesn't
     apply — see panel d for the FSK case where drift correction IS valid)
  6. Aggregate y_norm medians + SEMs across replicate plates

Outputs (NEW files; doesn't overwrite):
  data/panel_4b_drd1_v3.npz      — aggregated medians + SEMs per (cond, dose, bin)
  data/panel_4b_meta_drd1_v3.json — REPORTER_BG_OLD/NEW, FSK_CEILING, bin centres

Conditions extracted (matches v2 cache):
  WT (siNT), AC6 only (siAC7+9), AC7 only (siAC6+9), AC9 only (siAC6+7),
  AC6+AC7 (siAC9), AC6+AC9 (siAC7), AC7+AC9 (siAC6), Triple KD (siAC6+7+9)

Run:  python3 src/extract_panel_bc_from_npy.py
"""
from __future__ import annotations
import sys, os, re, glob, json, shutil
from pathlib import Path
from collections import defaultdict
import numpy as np

HERE          = Path(__file__).resolve().parent
BUNDLE_B      = HERE.parent
DATA_OUT_B    = BUNDLE_B / 'data'
THESIS_ROOT   = BUNDLE_B.parent.parent
DATA_ROOT     = THESIS_ROOT / 'DataGated_npy'
BUNDLE_C      = THESIS_ROOT / 'Figure_5' / 'panel_c_DRD1_doubles_predict'
DATA_OUT_C    = BUNDLE_C / 'data'

sys.path.insert(0, str(THESIS_ROOT / '_shared' / 'src'))
import qc_diagnostics as qc

FSK_CEILING    = 20.74
BATCH_CUTOFF   = 20260214
DOPAMINE_DOSES = [0.0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
N_BINS         = 9

# Pool tag → display condition name (matches v2 cache schema)
POOL_TO_COND = {
    'siNT-0ul':              'WT (siNT)',
    'siAC6-pool-2ul':        'AC7+AC9 (siAC6)',
    'siAC7-pool-2ul':        'AC6+AC9 (siAC7)',
    'siAC9-pool-2ul':        'AC6+AC7 (siAC9)',
    'siAC6AC7-pool-2ul':     'AC9 only (siAC6+7)',
    'siAC6AC9-pool-2ul':     'AC7 only (siAC6+9)',
    'siAC7AC9-pool-2ul':     'AC6 only (siAC7+9)',
    'siAC6AC7AC9-pool-3ul':  'Triple KD (siAC6+7+9)',
}
COND_FOLDER = {
    'WT (siNT)':              'HALO-DRD1__dopamine__baseline-siNT',
    'AC7+AC9 (siAC6)':        'HALO-DRD1__dopamine__siAC-knockdown',
    'AC6+AC9 (siAC7)':        'HALO-DRD1__dopamine__siAC-knockdown',
    'AC6+AC7 (siAC9)':        'HALO-DRD1__dopamine__siAC-knockdown',
    'AC9 only (siAC6+7)':     'HALO-DRD1__dopamine__siAC-knockdown',
    'AC7 only (siAC6+9)':     'HALO-DRD1__dopamine__siAC-knockdown',
    'AC6 only (siAC7+9)':     'HALO-DRD1__dopamine__siAC-knockdown',
    'Triple KD (siAC6+7+9)':  'HALO-DRD1__dopamine__siAC-knockdown',
}
COND_TO_POOL = {v: k for k, v in POOL_TO_COND.items()}

SIGNAS_FOLDER = 'HALO-DRD1__dopamine__siGNAS'

# ── Reporter floor (measured, batch-specific) ────────────────────────
def measure_reporter_floor(verbose=True):
    bg_old, bg_new = [], []
    signas_path = DATA_ROOT / SIGNAS_FOLDER
    for fp in sorted(glob.glob(str(signas_path / '*.npy'))):
        fname = os.path.basename(fp)
        if 'siGNAS-2ul' not in fname or '_dopamine_0_' not in fname:
            continue
        m = re.search(r'_(\d{8})\.npy$', fname)
        if not m: continue
        date_str = m.group(1)
        try:
            data = qc.load_and_gate(fp)
        except Exception:
            continue
        pea = data['channels']['PE-A']
        ratio = data['ratio']
        low_mask = pea < 660.0
        if low_mask.sum() < 50:
            continue
        bg_val = float(np.median(ratio[low_mask]))
        if int(date_str) <= BATCH_CUTOFF:
            bg_old.append(bg_val)
        else:
            bg_new.append(bg_val)
    bg_old_mean = float(np.mean(bg_old)) if bg_old else 1.0
    bg_new_mean = float(np.mean(bg_new)) if bg_new else 1.0
    if verbose:
        print(f'  Reporter floor (siGNAS 0-DA, low-PE-A median):')
        print(f'    old batch:  {bg_old_mean:.4f}  (n={len(bg_old)})')
        print(f'    new batch:  {bg_new_mean:.4f}  (n={len(bg_new)})')
    return bg_old_mean, bg_new_mean

# ── Per-condition extraction with explicit reporter_bg ───────────────
def extract_condition(cond, bin_edges, BG_OLD, BG_NEW, verbose=False):
    """Apply Fig 2_4 normalization to one condition. Returns per-(dose,bin)
    medians + SEMs across replicate plates."""
    folder = COND_FOLDER[cond]
    pool_tag = COND_TO_POOL[cond]
    folder_path = DATA_ROOT / folder

    # Per-file rows: (dose, bin) → list of y_norm across replicate plates
    per_dose_bin = defaultdict(list)

    for fp in sorted(glob.glob(str(folder_path / '*.npy'))):
        fname = os.path.basename(fp)
        # Match exact pool tag — robust against substring collisions
        # (e.g., "siAC6-pool-2ul" should not match "siAC6AC7-pool-2ul")
        if not re.search(rf'_{re.escape(pool_tag)}_', fname):
            continue
        # Skip col-11 vertical-orientation plates from 20260324
        m_well = re.match(r'^([A-H])(\d{1,2})_', fname)
        if m_well and int(m_well.group(2)) == 11:
            continue
        # Date for batch-aware reporter_bg
        m_date = re.search(r'_(\d{8})\.npy$', fname)
        if not m_date: continue
        date_str = m_date.group(1)
        bg = BG_OLD if int(date_str) <= BATCH_CUTOFF else BG_NEW
        denom = FSK_CEILING - bg
        # Dose
        m_dose = re.search(r'_dopamine_(0|[\d.]+(?:e[-+]?\d+)?)_', fname,
                           re.IGNORECASE)
        if not m_dose: continue
        dose = float(m_dose.group(1))
        try:
            data = qc.load_and_gate(fp)
        except Exception:
            if verbose: print(f'  SKIP {fname}: gating failed')
            continue
        # Bin
        for b in qc.bin_cells(data, bin_edges, min_cells=200):
            y_norm = (b['ratio_median'] - bg) / denom
            per_dose_bin[(dose, b['bin_id'])].append({
                'y_norm':       y_norm,
                'ratio_median': b['ratio_median'],
                'n_cells':      b['n_cells'],
                'bin_center':   b['bin_center'],
            })
    return per_dose_bin

def aggregate(per_dose_bin, doses, n_bins, bin_centres):
    medians = np.full((len(doses), n_bins), np.nan)
    sems    = np.full((len(doses), n_bins), np.nan)
    n_cells = np.zeros((len(doses), n_bins), dtype=np.int64)
    mask    = np.zeros((len(doses), n_bins), dtype=bool)
    for (dose, bid), entries in per_dose_bin.items():
        if dose not in doses or bid >= n_bins: continue
        ci = doses.index(dose)
        ys = np.array([e['y_norm'] for e in entries])
        n  = len(ys)
        # MEAN across plates (matches v2 cache's `y_norm_mean` field
        # produced by qc.extract_dose_response_with_qc)
        medians[ci, bid] = float(np.mean(ys))
        sems[ci, bid]    = float(np.std(ys, ddof=0) / np.sqrt(n)) if n >= 2 else 0.0
        n_cells[ci, bid] = int(np.sum([e['n_cells'] for e in entries]))
        mask[ci, bid]    = True
    return {'medians': medians, 'sems': sems, 'mask': mask,
            'n_cells': n_cells,
            'pea_centres': np.asarray(bin_centres),
            'conc':        np.asarray(doses)}

# ── Driver ───────────────────────────────────────────────────────────
def main():
    print('=' * 78)
    print('panels b + c — canonical extraction from .npy')
    print('=' * 78)

    print('\n[1/4] Reporter floor (batch-specific, measured)...')
    BG_OLD, BG_NEW = measure_reporter_floor()

    print('\n[2/4] Bin edges from canonical panel_4b_meta.json...')
    # The v2 cache used a specific bin-edge convention (10 edges log-spaced
    # over 135-3155 in linear PE-A, stored as log10 values in the meta).
    # Use those exact edges for reproducibility — recomputing from baseline
    # gives slightly different percentiles depending on which files are
    # included.
    with open(DATA_OUT_B / 'panel_4b_meta.json') as f:
        canonical_meta = json.load(f)
    log10_edges = canonical_meta['pea_edges_drd1']
    bin_edges = np.array([10**e for e in log10_edges])
    bin_centres = [float(np.sqrt(bin_edges[i] * bin_edges[i+1]))
                   for i in range(len(bin_edges)-1)]
    print(f'  bin edges (linear): {[f"{e:.0f}" for e in bin_edges]}')
    print(f'  bin centres:        {[f"{c:.0f}" for c in bin_centres]}')

    print('\n[3/4] Per-condition extraction...')
    out_per_cond = {}
    for cond in sorted(POOL_TO_COND.values()):
        per_dose_bin = extract_condition(cond, bin_edges, BG_OLD, BG_NEW)
        agg = aggregate(per_dose_bin, DOPAMINE_DOSES, N_BINS, bin_centres)
        out_per_cond[cond] = agg
        n_valid = int(agg['mask'].sum())
        print(f'  {cond:30}  {n_valid} valid (dose, bin) cells')

    print('\n[4/4] Save caches (mirrored to panel_b and panel_c)...')
    DATA_OUT_B.mkdir(exist_ok=True)
    DATA_OUT_C.mkdir(exist_ok=True)

    flat = {}
    for cond, d in out_per_cond.items():
        for k in ('medians','sems','mask','n_cells','pea_centres','conc'):
            flat[f'{cond}__{k}'] = d[k]
    out_path = DATA_OUT_B / 'panel_4b_drd1_v3.npz'
    np.savez_compressed(out_path, **flat, allow_pickle=False)
    shutil.copy(out_path, DATA_OUT_C / 'panel_4b_drd1_v3.npz')
    print(f'  → {out_path}')
    print(f'  → {DATA_OUT_C / "panel_4b_drd1_v3.npz"}')

    meta = {
        'REPORTER_BG_OLD': BG_OLD,
        'REPORTER_BG_NEW': BG_NEW,
        'REPORTER_BG': BG_NEW,                    # backcompat alias
        'DENOM': FSK_CEILING - BG_NEW,
        'FSK_CEILING': FSK_CEILING,
        'BATCH_CUTOFF': BATCH_CUTOFF,
        'N_PE': len(bin_centres),
        'pea_centres_drd1': list(map(float, bin_centres)),
        'pea_edges_drd1':   list(map(float, bin_edges)),
        'DOPAMINE_CONCS':   list(map(float, DOPAMINE_DOSES)),
        'CONDITIONS_DRD1':  sorted(out_per_cond.keys()),
        'EXTRACTION_NOTE': (
            'v3 — canonical extraction from DataGated_npy. Fig 2_4 normalization: '
            'measured reporter_bg per batch + FSK_CEILING. NO drift, NO contamination '
            'correction — those are applied at model-overlay time, not in the cache.'
        ),
    }
    meta_path = DATA_OUT_B / 'panel_4b_meta_drd1_v3.json'
    with open(meta_path, 'w') as f:
        json.dump(meta, f, indent=2)
    shutil.copy(meta_path, DATA_OUT_C / 'panel_4b_meta_drd1_v3.json')
    print(f'  → {meta_path}')
    print(f'  → {DATA_OUT_C / "panel_4b_meta_drd1_v3.json"}')

if __name__ == '__main__':
    main()
