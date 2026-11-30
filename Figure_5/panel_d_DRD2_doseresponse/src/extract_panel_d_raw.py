#!/usr/bin/env python3
"""
extract_panel_d_raw.py — re-extract panel d data directly from DataGated_npy.

Replaces the upstream-aggregated panel_4b_drd2fsk*.npz with a fresh extraction
that:
  1) Pulls all DRD2 + 10 µM forskolin .npy files from DataGated_npy/
  2) Applies Fig 2_4 normalization recipe:
       - Reporter-floor (batch-specific instrument background, measured
         from siGNAS 0-DA low-PE-A wells, batch cutoff 2026-02-14)
       - FSK ceiling = 20.74 (locked from Fig 3 v3)
       - y_norm = (Cit/KO − reporter_bg(date)) / (FSK_CEILING − reporter_bg(date))
  3) Per-plate per-row LINEAR FSK-drift correction
     (the per-replicate correction Jan asked for):
       - Each plate is one row of 7 wells (cols 1..7 = doses)
       - Per-well low-PE-A anchor = median Cit/KO at PE-A < 400
       - Linear fit anchor ~ α + β · col across the 7 wells
       - fsk_scale[col] = 1 / fitted_anchor(col)
       - Each well's binned signal is multiplied by fsk_scale to lift
         early-row wells up to plateau (last well = near-plateau)
       - Reversed-row exception: (20260411, B) was read R→L (legacy from
         Fig 2_4d_DRD2_PTX.py); none of the panel d plates are flagged.
  4) Per-PE-A binning into N=9 bins (matching the existing cache)
  5) Aggregate medians across plates per condition

Outputs (NEW files — don't overwrite the existing cache):
  data/panel_4b_drd2fsk_v3.npz          — corrected y_norm medians + SEMs per
                                           (cond, dose, PE-A bin), aggregated
                                           across plates
  data/panel_4b_drd2fsk_raw_v3.npz      — UNCORRECTED Cit/KO medians + SEMs
                                           (for left-panel display)
  data/panel_4b_drd2fsk_perplate_v3.npz — per-plate per-(dose, bin) values
                                           (preserves replicate granularity)
  data/panel_4b_meta_v3.json            — REPORTER_BG (per batch), DENOM,
                                           bin centres, FSK_CEILING

Run:  python3 src/extract_panel_d_raw.py
"""
from __future__ import annotations
import sys, os, re, glob, json
from pathlib import Path
from collections import defaultdict
import numpy as np

# ── Resolve paths ─────────────────────────────────────────────────────
HERE        = Path(__file__).resolve().parent
BUNDLE      = HERE.parent          # panel_d_DRD2_doseresponse/
DATA_OUT    = BUNDLE / 'data'
THESIS_ROOT = BUNDLE.parent.parent  # Fig2_6's parent = Thesis Writing/
DATA_ROOT   = THESIS_ROOT / 'DataGated_npy'

# Pull canonical QC tooling from _shared
sys.path.insert(0, str(THESIS_ROOT / '_shared' / 'src'))
import qc_diagnostics as qc

FSK_CEILING   = 20.74          # Fig 3 v3 / panel_4b convention
BATCH_CUTOFF  = 20260214       # YYYYMMDD; <= old batch, > new batch
LOW_PEA_FOR_ANCHOR = 400.0     # PE-A < this → "non-DRD2 cell" for drift anchor
LOW_PEA_MIN_CELLS  = 30        # min cells for a valid anchor
DOPAMINE_DOSES = [0.0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
N_BINS         = 9             # match existing cache

# Reversed-row exceptions (date, row_letter) → row_width — mirrors
# Fig2_4d_DRD2_PTX.py:309. None of panel d's plates are in this list,
# but we keep it for parity with the canonical recipe.
REVERSED_ROWS = {}             # e.g., ("20260411", "B"): 7

# ── Filename parsing ─────────────────────────────────────────────────
WELL_RE = re.compile(r'^([A-H])(\d{1,2})_')
DATE_RE = re.compile(r'_(\d{8})\.npy$')
DOSE_RE = re.compile(r'_dopamine_(0|[\d.]+(?:e[-+]?\d+)?)_', re.IGNORECASE)
POOL_RE = re.compile(r'_(si[A-Za-z0-9+]*-[a-z0-9-]+)(?:\+forskolin)', re.IGNORECASE)

# Map siRNA pool → condition name (matches existing cache schema)
POOL_TO_COND = {
    'siNT-0ul':            'WT (siNT)',
    'siAC6-pool-2ul':      'AC7+AC9 (siAC6)',
    'siAC7-pool-2ul':      'AC6+AC9 (siAC7)',
    'siAC9-pool-2ul':      'AC6+AC7 (siAC9)',
    'siAC6AC7-pool-2ul':   'AC9 only (siAC6+7)',
    'siAC7AC9-pool-2ul':   'AC6 only (siAC7+9)',
    'siAC6AC7AC9-pool-3ul':'Triple KD (siAC6+7+9)',
}

# Source folders (relative to DataGated_npy/)
DRD2_FOLDERS = [
    'HALO-DRD2__dopamine__baseline-siNT+forskolin',     # WT
    'HALO-DRD2__dopamine__siAC-knockdown+forskolin',    # all siAC pools
]

# Reporter-floor source: siGNAS 0-DA wells (Fig 2_4 convention)
SIGNAS_FOLDER = 'HALO-DRD1__dopamine__siGNAS'

def parse_well(fname: str):
    """Return (row_letter, col_int) from filename, or (None, None)."""
    m = WELL_RE.match(fname)
    if not m: return None, None
    return m.group(1), int(m.group(2))

def parse_date(fname: str):
    m = DATE_RE.search(fname)
    return m.group(1) if m else None

def parse_dose(fname: str):
    m = DOSE_RE.search(fname)
    return float(m.group(1)) if m else None

def parse_pool(fname: str):
    """Extract siRNA pool token (e.g. siAC6-pool-2ul, siNT-0ul)."""
    m = POOL_RE.search(fname)
    return m.group(1) if m else None

def read_position(date_str, row_letter, col):
    """Read-order index (1 = read first). Defaults to col (left-to-right)."""
    key = (date_str, row_letter)
    if key in REVERSED_ROWS:
        return REVERSED_ROWS[key] + 1 - col
    return col

# ─────────────────────────────────────────────────────────────────────
# 1. Reporter floor (batch-specific instrument background)
# ─────────────────────────────────────────────────────────────────────

def measure_reporter_floor(verbose=True):
    """siGNAS 0-DA low-PE-A median Cit/KO. Split by batch."""
    bg_old, bg_new = [], []
    signas_path = DATA_ROOT / SIGNAS_FOLDER
    for fp in sorted(glob.glob(str(signas_path / '*.npy'))):
        fname = os.path.basename(fp)
        if 'siGNAS-2ul' not in fname or '_dopamine_0_' not in fname:
            continue
        date_str = parse_date(fname)
        if date_str is None: continue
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
        print(f'    old batch (date <= {BATCH_CUTOFF}):  {bg_old_mean:.4f}  (n={len(bg_old)} plates)')
        print(f'    new batch (date >  {BATCH_CUTOFF}):  {bg_new_mean:.4f}  (n={len(bg_new)} plates)')
    return bg_old_mean, bg_new_mean

# ─────────────────────────────────────────────────────────────────────
# 2. Discover all panel-d wells with their metadata
# ─────────────────────────────────────────────────────────────────────

def discover_panel_d_wells(verbose=True):
    """Walk the two DRD2-FSK folders and return a list of well dicts."""
    wells = []
    for folder in DRD2_FOLDERS:
        folder_path = DATA_ROOT / folder
        for fp in sorted(glob.glob(str(folder_path / '*.npy'))):
            fname = os.path.basename(fp)
            row, col = parse_well(fname)
            date     = parse_date(fname)
            dose     = parse_dose(fname)
            pool     = parse_pool(fname)
            if None in (row, col, date, dose, pool):
                if verbose:
                    print(f'  SKIP unparseable: {fname}')
                continue
            cond = POOL_TO_COND.get(pool)
            if cond is None:
                if verbose:
                    print(f'  SKIP unknown pool {pool!r}: {fname}')
                continue
            wells.append({
                'fp': fp, 'fname': fname,
                'cond': cond, 'date': date,
                'row': row, 'col': col,
                'dose': dose,
                'plate_id': f'{date}_{row}',     # one plate = one (date, row)
                'read_pos': read_position(date, row, col),
            })
    if verbose:
        print(f'  Total panel-d wells: {len(wells)}')
        n_plates = len(set(w['plate_id'] for w in wells))
        print(f'  Total plates: {n_plates}')
        # Per-condition plate counts
        from collections import Counter
        cond_plates = defaultdict(set)
        for w in wells:
            cond_plates[w['cond']].add(w['plate_id'])
        print(f'  Per-condition plate counts:')
        for c, p in sorted(cond_plates.items()):
            print(f'    {c:30}  {len(p)} plates')
    return wells

# ─────────────────────────────────────────────────────────────────────
# 3. Per-plate per-row drift fit + per-bin extraction
# ─────────────────────────────────────────────────────────────────────

def extract_plate(plate_wells, bin_edges, reporter_bg_for_date,
                  verbose=False):
    """For one plate (= one row of 7 wells), apply per-row drift correction
    and return per-well per-bin records.

    Returns
    -------
    list[dict] : one dict per (well, valid PE-A bin) with keys:
        plate_id, cond, date, row, col, read_pos, dose, bin_id, bin_center,
        n_cells, ratio_raw, ratio_norm_uncorrected, ratio_norm,
        anchor_observed, anchor_fitted, fsk_scale
    """
    # First pass: load each well, compute low-PE-A anchor, store gated data
    wells_data = []
    for w in plate_wells:
        try:
            data = qc.load_and_gate(w['fp'])
        except Exception as e:
            if verbose: print(f'    SKIP {w["fname"]}: {e}')
            continue
        pea   = data['channels']['PE-A']
        ratio = data['ratio']
        bg    = reporter_bg_for_date(w['date'])
        # Per-well low-PE-A anchor in y_norm space
        low_mask = pea < LOW_PEA_FOR_ANCHOR
        if low_mask.sum() >= LOW_PEA_MIN_CELLS:
            anchor_raw = float(np.median(ratio[low_mask]))
            anchor_norm = (anchor_raw - bg) / (FSK_CEILING - bg)
        else:
            anchor_norm = np.nan
        wells_data.append({**w, 'data': data, 'bg': bg,
                           'anchor_observed': anchor_norm})

    if not wells_data:
        return []

    # Per-row LINEAR drift fit: anchor ~ α + β · read_pos
    valid = [(w['read_pos'], w['anchor_observed'])
             for w in wells_data
             if np.isfinite(w['anchor_observed']) and w['anchor_observed'] > 0]
    if len(valid) >= 2:
        rps, anchors = zip(*valid)
        coef = np.polyfit(rps, anchors, 1)
        beta, alpha = float(coef[0]), float(coef[1])
        def fitted_anchor(rp): return alpha + beta * rp
        # RELATIVE formulation: scale by (anchor_at_last_well / anchor[col]).
        # Last well = near-plateau, per Fig 2_4 convention. Equivalent to
        # 1/anchor when anchor_at_last ≈ 1 (panel d / FSK conditions); avoids
        # blow-up when anchor_at_last < 1 (panels b/c / no-FSK conditions).
        last_pos = max(rps)
        anchor_at_last = fitted_anchor(last_pos)
        if verbose:
            print(f'    drift fit: anchor = {alpha:+.3f} + {beta:+.4f} · read_pos '
                  f'(anchor at last={anchor_at_last:.3f})')
    else:
        fitted_anchor = lambda rp: 1.0
        anchor_at_last = 1.0
        if verbose:
            print(f'    drift fit: insufficient anchors → no correction')

    # Second pass: bin each well, apply per-well fsk_scale
    rows = []
    for w in wells_data:
        data = w['data']
        bg   = w['bg']
        denom = FSK_CEILING - bg
        anchor_fit = fitted_anchor(w['read_pos'])
        # Fig 2_4a-consistent recipe: scale up to the calibrated FSK plateau
        # (DENOM-frame value of 1.0), NOT to this plate's last-well anchor.
        # Justification: DENOM = FSK_CEILING - REPORTER_BG was calibrated from
        # the cAMPing1 sensor titration, so 1.0 in normalized units is the
        # universal target. Fig 2_4a does the same per-date (anchor → 1.0),
        # explicitly motivated by removing day-to-day FSK drift while keeping
        # the global ceiling. Per-plate per-row drift fitting (the v3 refinement
        # over Fig 2_4a's per-date approach) is preserved here.
        fsk_scale = (1.0 / anchor_fit) if anchor_fit > 0 else 1.0
        for b in qc.bin_cells(data, bin_edges, min_cells=200):
            ratio_raw = b['ratio_median']
            y_uncorr  = (ratio_raw - bg) / denom
            y_corr    = y_uncorr * fsk_scale
            rows.append({
                'plate_id': w['plate_id'], 'cond': w['cond'], 'date': w['date'],
                'row': w['row'], 'col': w['col'], 'read_pos': w['read_pos'],
                'dose': w['dose'], 'bin_id': b['bin_id'],
                'bin_center': b['bin_center'], 'n_cells': b['n_cells'],
                'ratio_raw': ratio_raw,                # absolute Cit/KO
                'ratio_norm_uncorrected': y_uncorr,    # before drift correction
                'ratio_norm': y_corr,                  # after drift correction
                'anchor_observed': w['anchor_observed'],
                'anchor_fitted': anchor_fit,
                'fsk_scale': fsk_scale,
            })
    return rows

# ─────────────────────────────────────────────────────────────────────
# 4. Aggregate across plates → per-(cond, dose, bin) cache
# ─────────────────────────────────────────────────────────────────────

def aggregate_to_cache(rows, conds, doses, n_bins, bin_centres):
    """Aggregate per-well per-bin rows into per-(cond, dose, bin) medians + SEMs.
    Returns three dicts keyed by cond → 2D arrays of shape (n_doses, n_bins):
        medians (corrected y_norm), sems, mask
    Plus raw Cit/KO equivalents.
    """
    out = {c: {'medians': np.full((len(doses), n_bins), np.nan),
               'sems':    np.full((len(doses), n_bins), np.nan),
               'mask':    np.zeros((len(doses), n_bins), dtype=bool),
               'raw_medians': np.full((len(doses), n_bins), np.nan),
               'raw_sems':    np.full((len(doses), n_bins), np.nan),
               'pea_centres': np.asarray(bin_centres, dtype=float),
               'conc':        np.asarray(doses, dtype=float)}
           for c in conds}

    # Group by (cond, dose, bin_id) and reduce
    groups = defaultdict(list)
    for r in rows:
        groups[(r['cond'], r['dose'], r['bin_id'])].append(r)

    for (cond, dose, bid), entries in groups.items():
        if cond not in out: continue
        ci = doses.index(dose)
        if bid >= n_bins: continue
        norm_vals = np.array([e['ratio_norm']  for e in entries])
        raw_vals  = np.array([e['ratio_raw']   for e in entries])
        n = max(len(norm_vals), 1)
        out[cond]['medians'][ci, bid]     = float(np.median(norm_vals))
        out[cond]['sems'][ci, bid]        = float(np.std(norm_vals, ddof=1) / np.sqrt(n)) if n >= 2 else 0.0
        out[cond]['raw_medians'][ci, bid] = float(np.median(raw_vals))
        out[cond]['raw_sems'][ci, bid]    = float(np.std(raw_vals, ddof=1) / np.sqrt(n)) if n >= 2 else 0.0
        out[cond]['mask'][ci, bid]        = True
    return out

# ─────────────────────────────────────────────────────────────────────
# 5. Save caches
# ─────────────────────────────────────────────────────────────────────

def save_caches(agg, rows, bin_centres, bin_edges, REPORTER_BG_OLD, REPORTER_BG_NEW):
    """Write the three new .npz caches + meta.json."""
    DATA_OUT.mkdir(exist_ok=True)

    # Cache 1: corrected y_norm aggregated
    flat = {}
    for cond, d in agg.items():
        for k in ('medians', 'sems', 'mask', 'pea_centres', 'conc'):
            flat[f'{cond}__{k}'] = d[k]
    np.savez_compressed(DATA_OUT / 'panel_4b_drd2fsk_v3.npz', **flat,
                        allow_pickle=False)

    # Cache 2: raw Cit/KO aggregated (left panel display, drift NOT applied)
    flat_raw = {}
    for cond, d in agg.items():
        flat_raw[f'{cond}__raw_medians'] = d['raw_medians']
        flat_raw[f'{cond}__raw_sems']    = d['raw_sems']
        flat_raw[f'{cond}__mask']        = d['mask']
        flat_raw[f'{cond}__pea_centres'] = d['pea_centres']
        flat_raw[f'{cond}__conc']        = d['conc']
    np.savez_compressed(DATA_OUT / 'panel_4b_drd2fsk_raw_v3.npz', **flat_raw,
                        allow_pickle=False)

    # Cache 3: per-plate granularity (preserves per-replicate values for any
    # later analysis — bar plots, plate-by-plate variance breakdowns, etc.)
    perplate = defaultdict(list)
    for r in rows:
        perplate['plate_id'].append(r['plate_id'])
        perplate['cond'].append(r['cond'])
        perplate['date'].append(r['date'])
        perplate['row'].append(r['row'])
        perplate['col'].append(r['col'])
        perplate['read_pos'].append(r['read_pos'])
        perplate['dose'].append(r['dose'])
        perplate['bin_id'].append(r['bin_id'])
        perplate['bin_center'].append(r['bin_center'])
        perplate['n_cells'].append(r['n_cells'])
        perplate['ratio_raw'].append(r['ratio_raw'])
        perplate['ratio_norm_uncorrected'].append(r['ratio_norm_uncorrected'])
        perplate['ratio_norm'].append(r['ratio_norm'])
        perplate['anchor_observed'].append(r['anchor_observed'])
        perplate['anchor_fitted'].append(r['anchor_fitted'])
        perplate['fsk_scale'].append(r['fsk_scale'])
    perplate_arr = {k: np.asarray(v) for k, v in perplate.items()}
    np.savez_compressed(DATA_OUT / 'panel_4b_drd2fsk_perplate_v3.npz',
                        **perplate_arr, allow_pickle=False)

    # Cache 4: meta — just JSON, mirrors the existing meta schema
    meta = {
        'REPORTER_BG_OLD': REPORTER_BG_OLD,
        'REPORTER_BG_NEW': REPORTER_BG_NEW,
        'REPORTER_BG': REPORTER_BG_NEW,    # backcompat alias (most plates are new-batch)
        'DENOM': FSK_CEILING - REPORTER_BG_NEW,
        'FSK_CEILING': FSK_CEILING,
        'BATCH_CUTOFF': BATCH_CUTOFF,
        'N_PE': len(bin_centres),
        'pea_centres_drd2fsk': list(map(float, bin_centres)),
        'pea_edges_drd2fsk':   list(map(float, bin_edges)),
        'DOPAMINE_CONCS':      list(map(float, DOPAMINE_DOSES)),
        'CONDITIONS_DRD2FSK':  sorted(agg.keys()),
        'EXTRACTION_NOTE': (
            'v3 — re-extracted from DataGated_npy with per-plate per-row '
            'linear FSK-drift correction (Fig 2_4 recipe). See '
            'src/extract_panel_d_raw.py.'
        ),
    }
    with open(DATA_OUT / 'panel_4b_meta_v3.json', 'w') as f:
        json.dump(meta, f, indent=2)

    print(f'\n→ {DATA_OUT}/panel_4b_drd2fsk_v3.npz')
    print(f'→ {DATA_OUT}/panel_4b_drd2fsk_raw_v3.npz')
    print(f'→ {DATA_OUT}/panel_4b_drd2fsk_perplate_v3.npz')
    print(f'→ {DATA_OUT}/panel_4b_meta_v3.json')

# ─────────────────────────────────────────────────────────────────────
# 6. Driver
# ─────────────────────────────────────────────────────────────────────

def main():
    print('=' * 78)
    print('panel d re-extraction (per-plate per-row drift correction)')
    print('=' * 78)

    print('\n[1/5] Measure reporter-floor (batch-specific)...')
    REPORTER_BG_OLD, REPORTER_BG_NEW = measure_reporter_floor()
    def reporter_bg_for_date(d):
        return REPORTER_BG_OLD if int(d) <= BATCH_CUTOFF else REPORTER_BG_NEW

    print('\n[2/5] Discover panel-d wells...')
    wells = discover_panel_d_wells()

    print('\n[3/5] Compute absolute PE-A bin edges...')
    # Use the WT folder (baseline-siNT) to define bin edges so the binning
    # is anchored to the same reference as the other panels.
    bin_edges = qc.compute_absolute_bin_edges(
        str(DATA_ROOT), DRD2_FOLDERS[0],
        n_bins=N_BINS, verbose=True,
    )
    bin_centres = [float(np.sqrt(bin_edges[i] * bin_edges[i+1]))
                   for i in range(len(bin_edges)-1)]

    print('\n[4/5] Per-plate extraction with drift correction...')
    plates = defaultdict(list)
    for w in wells:
        plates[w['plate_id']].append(w)
    all_rows = []
    for pid in sorted(plates.keys()):
        plate_wells = plates[pid]
        cond = plate_wells[0]['cond']
        rows = extract_plate(plate_wells, bin_edges, reporter_bg_for_date,
                             verbose=False)
        # Drift summary: anchor at col=1 vs col=7
        anchors_1 = [r['anchor_observed'] for r in rows if r['col'] == 1]
        anchors_7 = [r['anchor_observed'] for r in rows if r['col'] == 7]
        a1 = anchors_1[0] if anchors_1 and np.isfinite(anchors_1[0]) else float('nan')
        a7 = anchors_7[0] if anchors_7 and np.isfinite(anchors_7[0]) else float('nan')
        print(f'  {pid:25} {cond:30}  {len(rows):3} bin-rows  '
              f'(anchor col1→col7: {a1:.3f}→{a7:.3f})')
        all_rows.extend(rows)
    print(f'\n  Total bin-rows across all plates: {len(all_rows)}')

    print('\n[5/5] Aggregate + save caches...')
    conds = sorted(set(r['cond'] for r in all_rows))
    agg = aggregate_to_cache(all_rows, conds, DOPAMINE_DOSES, N_BINS, bin_centres)
    save_caches(agg, all_rows, bin_centres, bin_edges,
                REPORTER_BG_OLD, REPORTER_BG_NEW)

    # Spot-check: print WT corrected y_norm at high PE-A bin
    print('\n=== Spot check: WT (siNT) corrected y_norm at bin 8 (highest PE-A) ===')
    print(f'  PE-A: {bin_centres[-1]:.0f}')
    if 'WT (siNT)' in agg:
        wt = agg['WT (siNT)']
        print('  doses:    ' + ' '.join(f'{c:9.1e}' for c in DOPAMINE_DOSES))
        print('  y_norm:   ' + ' '.join(f'{v:9.3f}' for v in wt['medians'][:, -1]))
        print('  raw Cit/KO:' + ' '.join(f'{v:9.3f}' for v in wt['raw_medians'][:, -1]))

if __name__ == '__main__':
    main()
