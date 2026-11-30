"""
qc_diagnostics.py — QC & preprocessing diagnostics for dopamine receptor data.

Designed to be sourced by analysis notebooks. Provides modular QC functions
that can be called selectively depending on the data type (singles, combos,
AC knockdowns, controls).

Usage in notebooks:
    import sys
    sys.path.insert(0, SRC_ROOT)
    from qc_diagnostics import (
        load_and_gate,
        compute_per_file_qc,
        run_qc_panel,
        compute_forskolin_ceilings,
        compute_absolute_bin_edges,
        bin_cells,
        normalize_standard,              # ★ default: preserves constitutive activity
        normalize_vehicle_subtracted,    # analytical: isolates ligand-induced signal
        per_bin_vehicle_background,      # compute per-bin 0nM backgrounds
        extract_dose_response_with_qc,   # full pipeline
        compare_normalization_strategies,
        plot_pea_distribution_overlay,
        plot_bg_timeseries,
        # Constants
        FSK_CEILING,
        INSTRUMENT_BG_OLD_BATCH,
        INSTRUMENT_BG_NEW_BATCH,
    )

Date: 2026-04-05
"""

import os
import re
import glob
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Optional

# ═══════════════════════════════════════════════════════════════════════
# CONSTANTS
# ═══════════════════════════════════════════════════════════════════════

CHANNEL_ALIASES = {
    "FL1-A": "Citrine_FITC-A", "FL1-H": "Citrine_FITC-H",
    "FL7-A": "KO525-A",        "FL7-H": "KO525-H",
    "FL3-A": "APC-A",          "FL3-H": "APC-H",
    "FL10-A": "PE-A",          "FL10-H": "PE-H",
    "FSC-A": "FSC-A",          "FSC-H": "FSC-H",
    "SSC-A": "SSC-A",          "SSC-H": "SSC-H",
    "FSC-Width": "FSC-Width",  "Time": "Time",
}

DEFAULT_GATE_THRESH = 1.0
DEFAULT_PEA_THRESH_LOW = 120.0    # Below this, contamination-heavy
DEFAULT_PEA_MAX = 4310.0          # Above this, sensor saturated
DEFAULT_MIN_CELLS = 200
DEFAULT_BG_PEA_THRESH = 660.0     # Low-PE-A proxy for background

# ═══════════════════════════════════════════════════════════════════════
# 1. FILE LOADING & GATING
# ═══════════════════════════════════════════════════════════════════════

def load_and_gate(filepath: str, gate_thresh: float = DEFAULT_GATE_THRESH):
    """
    Load a single .npy file, apply sensor-positive gate, return channels.

    Returns
    -------
    dict with keys:
        'raw_arr'      : original structured array
        'n_total'      : total cells before gate
        'n_gated'      : cells after gate
        'gate_frac'    : fraction passing gate
        'cit'          : gated Citrine (FL1-A) array
        'ko'           : gated KO525 (FL7-A) array
        'ratio'        : gated Cit/KO ratio
        'channels'     : dict of all gated channel arrays (renamed)
    """
    arr = np.load(filepath, allow_pickle=True)
    if not arr.dtype.names:
        raise ValueError(f"Not a structured array: {filepath}")

    # Build renamed channel dict
    renamed = {}
    for orig, alias in CHANNEL_ALIASES.items():
        if orig in arr.dtype.names:
            renamed[alias] = arr[orig]

    cit = renamed.get("Citrine_FITC-A")
    ko = renamed.get("KO525-A")
    if cit is None or ko is None:
        raise ValueError(f"Missing Citrine or KO channel: {filepath}")

    n_total = len(arr)
    mask = (cit > gate_thresh) & (ko > gate_thresh)
    n_gated = int(mask.sum())

    if n_gated == 0:
        raise ValueError(f"No cells pass gate: {filepath}")

    return {
        'raw_arr': arr,
        'n_total': n_total,
        'n_gated': n_gated,
        'gate_frac': n_gated / n_total if n_total > 0 else 0,
        'cit': cit[mask],
        'ko': ko[mask],
        'ratio': cit[mask] / ko[mask],
        'channels': {k: v[mask] for k, v in renamed.items()},
    }

# ═══════════════════════════════════════════════════════════════════════
# 2. PER-FILE QC METRICS
# ═══════════════════════════════════════════════════════════════════════

def compute_per_file_qc(filepath: str, gate_thresh: float = DEFAULT_GATE_THRESH):
    """
    Compute QC metrics for a single .npy file.

    Returns dict with:
        filepath, filename, date, n_total, n_gated, gate_frac,
        median_ratio, mean_ratio, std_ratio,
        median_cit, median_ko, cit_ko_pearson,
        median_pea, median_apca,
        median_fsc, median_ssc,
        bg_ratio (low-PE-A proxy background)
    """
    fname = os.path.basename(filepath)

    # Extract date from filename
    date_match = re.search(r'(\d{8})\.npy$', fname)
    date_str = date_match.group(1) if date_match else "unknown"

    data = load_and_gate(filepath, gate_thresh)
    ch = data['channels']

    # Cit-KO correlation (sensor health check)
    cit_ko_corr = float(np.corrcoef(data['cit'], data['ko'])[0, 1])

    # PE-A / APC-A medians
    pe_a = ch.get('PE-A')
    apc_a = ch.get('APC-A')
    median_pea = float(np.median(pe_a)) if pe_a is not None else np.nan
    median_apca = float(np.median(apc_a)) if apc_a is not None else np.nan

    # FSC/SSC (cell size/granularity)
    fsc_a = ch.get('FSC-A')
    ssc_a = ch.get('SSC-A')
    median_fsc = float(np.median(fsc_a)) if fsc_a is not None else np.nan
    median_ssc = float(np.median(ssc_a)) if ssc_a is not None else np.nan

    # Background proxy: low-PE-A cells (PE-A < 660)
    bg_ratio = np.nan
    if pe_a is not None:
        low_pe = pe_a < DEFAULT_BG_PEA_THRESH
        if low_pe.sum() > 50:
            bg_ratio = float(np.median(data['ratio'][low_pe]))

    return {
        'filepath': filepath,
        'filename': fname,
        'date': date_str,
        'n_total': data['n_total'],
        'n_gated': data['n_gated'],
        'gate_frac': data['gate_frac'],
        'median_ratio': float(np.median(data['ratio'])),
        'mean_ratio': float(np.mean(data['ratio'])),
        'std_ratio': float(np.std(data['ratio'])),
        'median_cit': float(np.median(data['cit'])),
        'median_ko': float(np.median(data['ko'])),
        'cit_ko_pearson': cit_ko_corr,
        'median_pea': median_pea,
        'median_apca': median_apca,
        'median_fsc': median_fsc,
        'median_ssc': median_ssc,
        'bg_ratio': bg_ratio,
    }

def run_qc_panel(
    data_dir: str,
    *,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    min_cells: int = DEFAULT_MIN_CELLS,
    min_cit_ko_corr: float = 0.7,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Run QC on all .npy files in a directory (non-recursive).

    Returns DataFrame with one row per file, plus flag columns:
        flag_low_cells   : n_gated < min_cells
        flag_low_corr    : cit_ko_pearson < min_cit_ko_corr
        flag_any         : any flag raised

    Parameters
    ----------
    data_dir : str
        Path to a condition folder (e.g., DataGated_npy/HALO-DRD1__dopamine__baseline/)
    """
    npy_files = sorted(glob.glob(os.path.join(data_dir, "*.npy")))
    if not npy_files and verbose:
        print(f"No .npy files found in {data_dir}")
        return pd.DataFrame()

    rows = []
    for fp in npy_files:
        try:
            qc = compute_per_file_qc(fp, gate_thresh)
            rows.append(qc)
        except Exception as e:
            if verbose:
                print(f"  SKIP {os.path.basename(fp)}: {e}")
            rows.append({
                'filepath': fp, 'filename': os.path.basename(fp),
                'date': 'error', 'n_gated': 0, 'flag_any': True
            })

    df = pd.DataFrame(rows)

    # Add flags
    if 'n_gated' in df.columns:
        df['flag_low_cells'] = df['n_gated'] < min_cells
    if 'cit_ko_pearson' in df.columns:
        df['flag_low_corr'] = df['cit_ko_pearson'] < min_cit_ko_corr
    flag_cols = [c for c in df.columns if c.startswith('flag_') and c != 'flag_any']
    if flag_cols:
        df['flag_any'] = df[flag_cols].any(axis=1)

    if verbose:
        n_flagged = df['flag_any'].sum() if 'flag_any' in df.columns else 0
        print(f"QC: {len(df)} files, {n_flagged} flagged")
        if n_flagged > 0:
            flagged = df[df['flag_any']]
            for _, row in flagged.iterrows():
                reasons = [c.replace('flag_', '') for c in flag_cols
                           if c in row and row[c]]
                print(f"  ⚠ {row['filename']}: {', '.join(reasons)}")

    return df

# ═══════════════════════════════════════════════════════════════════════
# 3. FORSKOLIN CEILINGS & BACKGROUND
# ═══════════════════════════════════════════════════════════════════════

def compute_forskolin_ceilings(
    data_root: str,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Collect all forskolin ceiling measurements across the dataset.

    Scans control__forskolin, control__baseline-siNT, and control__siAC-knockdown
    folders for files with forskolin in the name.

    Returns DataFrame with columns:
        filename, date, condition, median_ratio, n_cells, source_folder
    """
    control_dirs = [
        ("control__forskolin", "forskolin"),
        ("control__baseline-siNT", "siNT"),
        ("control__siAC-knockdown", "siAC-control"),
    ]

    rows = []
    for dirname, source in control_dirs:
        dirpath = os.path.join(data_root, dirname)
        if not os.path.isdir(dirpath):
            continue
        for f in sorted(os.listdir(dirpath)):
            if not f.endswith('.npy'):
                continue
            # Only count forskolin-treated files (not vehicle/0 conc)
            fname_lower = f.lower()
            if 'forskolin_0_' in fname_lower or 'forskolin_0.' in fname_lower:
                # This is a vehicle control for the forskolin experiment
                # Include it but label differently
                pass

            try:
                data = load_and_gate(os.path.join(dirpath, f), gate_thresh)
                date_match = re.search(r'(\d{8})\.npy$', f)
                date_str = date_match.group(1) if date_match else "unknown"

                # Determine if this is a forskolin-treated or vehicle file
                # Parse concentration from filename
                conc_match = re.search(r'forskolin[_-](\d[eE.\-\d]+)', f)
                is_fsk = conc_match is not None and float(conc_match.group(1).replace('_', '')) > 0

                # Also check if forskolin appears as a non-zero concentration
                if not is_fsk and 'forskolin_1e' in fname_lower:
                    is_fsk = True
                if not is_fsk and 'forskolin-1e' in fname_lower:
                    is_fsk = True

                rows.append({
                    'filename': f,
                    'date': date_str,
                    'condition': source,
                    'is_forskolin': is_fsk,
                    'median_ratio': float(np.median(data['ratio'])),
                    'n_cells': data['n_gated'],
                    'source_folder': dirname,
                })
            except Exception as e:
                if verbose:
                    print(f"  SKIP {f}: {e}")

    df = pd.DataFrame(rows)
    if verbose and not df.empty:
        fsk = df[df['is_forskolin']]
        veh = df[~df['is_forskolin']]
        if not fsk.empty:
            print(f"Forskolin ceilings (n={len(fsk)} files):")
            for _, row in fsk.iterrows():
                print(f"  {row['date']} {row['condition']:15s} "
                      f"ratio={row['median_ratio']:.2f}  N={row['n_cells']}")
            print(f"  Grand mean: {fsk['median_ratio'].mean():.2f} "
                  f"± {fsk['median_ratio'].std():.2f}")
        if not veh.empty:
            print(f"Vehicle backgrounds (n={len(veh)} files):")
            for _, row in veh.iterrows():
                print(f"  {row['date']} {row['condition']:15s} "
                      f"ratio={row['median_ratio']:.2f}  N={row['n_cells']}")

    return df

def compute_backgrounds(
    data_root: str,
    condition_dirs: list[str],
    pe_a_threshold: float = DEFAULT_BG_PEA_THRESH,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    verbose: bool = True,
) -> dict:
    """
    Compute per-date background from low-PE-A cells across specified folders.

    For each .npy file, computes median Cit/KO for cells with PE-A < threshold.
    Aggregates per date (mean of per-file medians).

    Parameters
    ----------
    data_root : str
        Path to DataGated_npy/
    condition_dirs : list[str]
        Condition folder names to scan for background estimation.
        E.g. ["HALO-DRD1__dopamine__baseline", "control__PBS"]

    Returns
    -------
    dict[str, float] : {date_str: background_ratio}
    """
    date_values = {}
    for cond in condition_dirs:
        dirpath = os.path.join(data_root, cond)
        if not os.path.isdir(dirpath):
            continue
        for f in sorted(os.listdir(dirpath)):
            if not f.endswith('.npy'):
                continue
            try:
                data = load_and_gate(os.path.join(dirpath, f), gate_thresh)
                pe_a = data['channels'].get('PE-A')
                if pe_a is None:
                    continue
                low_pe = pe_a < pe_a_threshold
                if low_pe.sum() < 50:
                    continue

                date_match = re.search(r'(\d{8})\.npy$', f)
                date_str = date_match.group(1) if date_match else "unknown"

                bg_val = float(np.median(data['ratio'][low_pe]))
                date_values.setdefault(date_str, []).append(bg_val)
            except Exception:
                continue

    bg = {d: float(np.mean(vals)) for d, vals in date_values.items()}

    if verbose:
        print("Per-date backgrounds (low-PE-A proxy):")
        for d in sorted(bg):
            print(f"  {d}: {bg[d]:.2f}  (n={len(date_values[d])} files)")

    return bg

# ═══════════════════════════════════════════════════════════════════════
# 4. NORMALIZATION CONSTANTS & FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════

# --- Normalization constants (revised 2026-04-05) ---
# Cleaned forskolin ceiling: 7 measurements after excluding Feb 8 H2
# outlier, siAC6+fsk, and siAC7+fsk (forskolin-sensitive ACs).
FSK_CEILING = 20.74
FSK_CEILING_SD = 0.97
FSK_CEILING_N = 7

# Instrument-only background (low-PE-A bins 0-5, no receptor present).
# This is the NON-BIOLOGICAL baseline: instrument autofluorescence +
# sensor resting ratio in cells with no receptor expression.
# Constitutive GPCR activity is NOT included — that is real biology.
INSTRUMENT_BG_OLD_BATCH = 5.28   # pre-Feb 14 (Hi mRNA)
INSTRUMENT_BG_NEW_BATCH = 3.41   # post-Feb 14 (Lo+Int mRNA)
BATCH_CUTOFF_DATE = 20260214

def per_bin_vehicle_background(
    data_root: str,
    condition_dir: str,
    bin_edges: np.ndarray,
    *,
    channel: str = "PE-A",
    min_cells: int = DEFAULT_MIN_CELLS,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    date_filter: list[str] = None,
    filename_filter: str = None,
    verbose: bool = True,
) -> dict:
    """
    Compute per-bin vehicle (0 nM DA) background from the same condition.

    For each PE-A bin, finds the median Cit/KO at 0 nM DA across all
    vehicle files in the condition folder. This captures:
      - Instrument baseline
      - GPCR constitutive (basal) activity at each expression level
      - Expression-dependent autofluorescence

    Parameters
    ----------
    data_root : str
        Path to DataGated_npy/
    condition_dir : str
        Condition folder (e.g. "HALO-DRD1__dopamine__baseline")
    bin_edges : np.ndarray
        Absolute bin edges from compute_absolute_bin_edges()
    date_filter : list[str], optional
        Restrict to specific dates
    filename_filter : str, optional
        Regex pattern to filter filenames (e.g. "siNT" to only use siNT files)

    Returns
    -------
    dict with:
        'per_bin_bg'  : dict {bin_id: median_ratio at 0 nM}
        'per_bin_n'   : dict {bin_id: total cell count across vehicle files}
        'per_date_bg' : dict {date: {bin_id: median_ratio}}
        'vehicle_files': list of filenames used
    """
    dirpath = os.path.join(data_root, condition_dir)
    npy_files = sorted(glob.glob(os.path.join(dirpath, "*.npy")))

    # Identify vehicle (0 nM) files
    vehicle_files = []
    for fp in npy_files:
        fname = os.path.basename(fp)
        # Match 0 concentration: dopamine_0_, dopamine_0.0_, or _0_nM etc
        conc_match = re.search(
            r'(?:dopamine|quinpirole|skf|quindop)[_]?(0|0\.0)(?:_|\.npy)',
            fname, re.IGNORECASE
        )
        if conc_match:
            if date_filter:
                date_match = re.search(r'(\d{8})\.npy$', fname)
                if date_match and date_match.group(1) not in date_filter:
                    continue
            if filename_filter and not re.search(filename_filter, fname):
                continue
            vehicle_files.append(fp)

    if not vehicle_files:
        raise ValueError(
            f"No vehicle (0 nM) files found in {condition_dir}. "
            f"Per-bin background requires 0 nM DA controls."
        )

    # Collect per-bin ratios from all vehicle files
    bin_ratios = {}      # {bin_id: [all ratio values pooled]}
    per_date_bg = {}     # {date: {bin_id: median}}

    for fp in vehicle_files:
        fname = os.path.basename(fp)
        date_match = re.search(r'(\d{8})\.npy$', fname)
        date_str = date_match.group(1) if date_match else "unknown"

        try:
            data = load_and_gate(fp, gate_thresh)
        except Exception as e:
            if verbose:
                print(f"  SKIP vehicle {fname}: {e}")
            continue

        bins = bin_cells(data, bin_edges, channel=channel, min_cells=1)

        date_bins = {}
        for b in bins:
            bid = b['bin_id']
            # For pooled: collect per-file median
            bin_ratios.setdefault(bid, []).append(b['ratio_median'])
            date_bins[bid] = b['ratio_median']

        per_date_bg[date_str] = date_bins

    # Aggregate: median of per-file medians for each bin
    per_bin_bg = {}
    per_bin_n = {}
    for bid, vals in bin_ratios.items():
        per_bin_bg[bid] = float(np.median(vals))
        per_bin_n[bid] = len(vals)

    if verbose:
        print(f"Per-bin vehicle backgrounds from {len(vehicle_files)} files:")
        for bid in sorted(per_bin_bg):
            print(f"  bin {bid:2d}: bg={per_bin_bg[bid]:.2f}  "
                  f"(n={per_bin_n[bid]} files)")

    return {
        'per_bin_bg': per_bin_bg,
        'per_bin_n': per_bin_n,
        'per_date_bg': per_date_bg,
        'vehicle_files': [os.path.basename(f) for f in vehicle_files],
    }

def get_instrument_bg(batch_date: str = None, instrument_bg: float = None) -> float:
    """
    Resolve instrument background from explicit value or batch date.

    Parameters
    ----------
    batch_date : str, optional
        YYYYMMDD date string to auto-detect batch
    instrument_bg : float, optional
        Explicit instrument background (overrides batch_date)

    Returns
    -------
    float : instrument background value
    """
    if instrument_bg is not None:
        return instrument_bg
    if batch_date is not None:
        date_int = int(batch_date)
        return (INSTRUMENT_BG_OLD_BATCH if date_int < BATCH_CUTOFF_DATE
                else INSTRUMENT_BG_NEW_BATCH)
    # Fallback: average
    warnings.warn(
        "No batch_date or instrument_bg provided; using average. "
        "Pass batch_date or instrument_bg for best accuracy."
    )
    return (INSTRUMENT_BG_OLD_BATCH + INSTRUMENT_BG_NEW_BATCH) / 2.0

def normalize_standard(
    ratio_median: float,
    fsk_ceiling: float = FSK_CEILING,
    instrument_bg: float = None,
    batch_date: str = None,
) -> float:
    """
    ★ DEFINITIVE normalization: instrument-bg subtraction + forskolin ceiling.

    Formula:
        y_norm = (ratio - instrument_bg) / (fsk_ceiling - instrument_bg)

    This PRESERVES constitutive (basal) GPCR activity, which increases
    with receptor expression level — important biology for the paper.
    Only the non-biological instrument offset is removed.

    Parameters
    ----------
    ratio_median : float
        Median Cit/KO in a given bin at a given DA concentration
    fsk_ceiling : float
        Forskolin ceiling (default: 20.74, pooled clean mean)
    instrument_bg : float, optional
        Instrument-only background. If None, inferred from batch_date.
    batch_date : str, optional
        YYYYMMDD — used to pick old vs new batch instrument_bg

    Returns
    -------
    float : normalized response (0 ≈ sensor resting, 1 ≈ forskolin max)
        Values > 0 at vehicle reflect constitutive receptor activity.
        Values > 1 at high expression reflect activation of all ACs.
    """
    inst_bg = get_instrument_bg(batch_date, instrument_bg)
    denom = fsk_ceiling - inst_bg
    if denom <= 0:
        return np.nan
    return (ratio_median - inst_bg) / denom

def normalize_vehicle_subtracted(
    ratio_median: float,
    bin_vehicle_bg: float,
    fsk_ceiling: float = FSK_CEILING,
    instrument_bg: float = None,
    batch_date: str = None,
) -> float:
    """
    ANALYTICAL normalization: per-bin vehicle subtraction + forskolin ceiling.

    Formula:
        y_norm = (ratio - bg_bin_0nM) / (fsk_ceiling - instrument_bg)

    This removes constitutive activity, isolating only the LIGAND-INDUCED
    signal. Useful for comparing ligand-induced responses across batches
    with different receptor:sensor stoichiometries, but NOT for figures
    where constitutive activity is informative.

    Parameters
    ----------
    ratio_median : float
        Median Cit/KO in a given bin at a given DA concentration
    bin_vehicle_bg : float
        Median Cit/KO at 0 nM DA in the same PE-A bin
    fsk_ceiling : float
        Forskolin ceiling (default: 20.74)
    instrument_bg : float, optional
        Instrument-only background. If None, inferred from batch_date.
    batch_date : str, optional
        YYYYMMDD — used to pick batch instrument_bg

    Returns
    -------
    float : normalized ligand-induced response (0 = vehicle by construction)
    """
    inst_bg = get_instrument_bg(batch_date, instrument_bg)
    denom = fsk_ceiling - inst_bg
    if denom <= 0:
        return np.nan
    return (ratio_median - bin_vehicle_bg) / denom

# Keep old name as alias for backward compatibility
normalize_per_bin = normalize_vehicle_subtracted

def normalize_ratio(
    ratio_median: float,
    bg_date: float,
    sys_max: float,
    bg_global: float,
) -> float:
    """
    LEGACY normalization: y_norm = (signal - bg_date) / (sys_max - bg_global)

    Deprecated in favor of normalize_per_bin(). Kept for comparison only.
    """
    denom = sys_max - bg_global
    if denom <= 0:
        return np.nan
    return (ratio_median - bg_date) / denom

def compare_normalization_strategies(
    data_root: str,
    condition_dir: str,
    backgrounds: dict,
    forskolin_df: pd.DataFrame,
    n_bins: int = 14,
    pct_lo: float = 2.0,
    pct_hi: float = 95.0,
    min_cells: int = DEFAULT_MIN_CELLS,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    verbose: bool = True,
) -> dict:
    """
    Compare normalization strategies for a given condition.

    Strategies:
      A) Global ceiling: single sys_max = mean of all forskolin measurements
      B) Per-batch ceiling: old batch (pre Feb 14) vs new batch (post Feb 14)
      C) Per-date ceiling: use closest forskolin measurement for each date

    Returns dict with:
      'strategies' : dict of strategy_name → {sys_max, bg_global, denom}
      'per_file_norm' : DataFrame with columns for each strategy
    """
    fsk_only = forskolin_df[forskolin_df['is_forskolin']].copy()
    if fsk_only.empty:
        raise ValueError("No forskolin ceiling data available")

    # Define strategies
    grand_mean = float(fsk_only['median_ratio'].mean())

    # Batch split at Feb 14
    fsk_only['date_int'] = fsk_only['date'].astype(int)
    old_fsk = fsk_only[fsk_only['date_int'] < 20260214]
    new_fsk = fsk_only[fsk_only['date_int'] >= 20260214]
    old_ceiling = float(old_fsk['median_ratio'].mean()) if not old_fsk.empty else grand_mean
    new_ceiling = float(new_fsk['median_ratio'].mean()) if not new_fsk.empty else grand_mean

    # Per-date: closest available forskolin date
    fsk_dates = {}
    for _, row in fsk_only.iterrows():
        fsk_dates.setdefault(row['date'], []).append(row['median_ratio'])
    fsk_date_means = {d: np.mean(v) for d, v in fsk_dates.items()}

    strategies = {
        'global': {'sys_max': grand_mean, 'label': f'Global (sys_max={grand_mean:.2f})'},
        'per_batch': {
            'sys_max_old': old_ceiling,
            'sys_max_new': new_ceiling,
            'label': f'Per-batch (old={old_ceiling:.2f}, new={new_ceiling:.2f})',
        },
        'per_date': {
            'ceilings': fsk_date_means,
            'label': f'Per-date ({len(fsk_date_means)} dates)',
        },
    }

    if verbose:
        print("Normalization strategies:")
        for name, info in strategies.items():
            print(f"  {name}: {info['label']}")

    return strategies

# ═══════════════════════════════════════════════════════════════════════
# 5. PE-A / APC-A DISTRIBUTION DIAGNOSTICS
# ═══════════════════════════════════════════════════════════════════════

def compute_pea_distribution(
    data_dir: str,
    gate_thresh: float = DEFAULT_GATE_THRESH,
) -> dict:
    """
    Pool PE-A values from all files in a condition folder.

    Returns dict with:
        'pe_a_all'      : concatenated PE-A array
        'per_date'      : {date: PE-A array}
        'per_file'      : list of (filename, PE-A array)
        'n_files'       : number of files
    """
    per_date = {}
    per_file = []

    for f in sorted(os.listdir(data_dir)):
        if not f.endswith('.npy'):
            continue
        try:
            data = load_and_gate(os.path.join(data_dir, f), gate_thresh)
            pe_a = data['channels'].get('PE-A')
            if pe_a is None:
                continue
            date_match = re.search(r'(\d{8})\.npy$', f)
            date_str = date_match.group(1) if date_match else "unknown"
            per_date.setdefault(date_str, []).append(pe_a)
            per_file.append((f, pe_a))
        except Exception:
            continue

    all_pea = np.concatenate([pea for _, pea in per_file]) if per_file else np.array([])

    # Merge per-date arrays
    per_date_merged = {d: np.concatenate(arrs) for d, arrs in per_date.items()}

    return {
        'pe_a_all': all_pea,
        'per_date': per_date_merged,
        'per_file': per_file,
        'n_files': len(per_file),
    }

def plot_pea_distribution_overlay(
    baseline_dist: dict,
    test_dist: dict,
    bin_edges: np.ndarray = None,
    baseline_label: str = "Baseline",
    test_label: str = "Test",
    title: str = "PE-A Distribution Comparison",
    pea_max: float = DEFAULT_PEA_MAX,
    ax=None,
):
    """
    Overlay PE-A histograms of baseline vs test condition.

    If bin_edges provided, overlays them as vertical lines with cell
    count annotations (green ≥200, yellow 50-200, red <50).
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(10, 4))

    log_bins = np.logspace(
        np.log10(max(1, np.percentile(baseline_dist['pe_a_all'], 1))),
        np.log10(np.percentile(baseline_dist['pe_a_all'], 99.5)),
        80
    )

    ax.hist(baseline_dist['pe_a_all'], bins=log_bins, alpha=0.5,
            density=True, label=baseline_label, color='steelblue')
    ax.hist(test_dist['pe_a_all'], bins=log_bins, alpha=0.5,
            density=True, label=test_label, color='coral')

    if bin_edges is not None:
        for edge in bin_edges:
            ax.axvline(edge, color='gray', ls='--', alpha=0.3, lw=0.8)

    ax.axvline(pea_max, color='red', ls='-', lw=1.5, alpha=0.7, label=f'PEA_MAX={pea_max}')

    ax.set_xscale('log')
    ax.set_xlabel('PE-A (log scale)')
    ax.set_ylabel('Density')
    ax.set_title(title)
    ax.legend(fontsize=9)

    return ax

def plot_bg_timeseries(backgrounds: dict, ax=None):
    """Plot per-date background as a time series."""
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(8, 3))

    dates = sorted(backgrounds.keys())
    vals = [backgrounds[d] for d in dates]

    ax.plot(range(len(dates)), vals, 'o-', color='steelblue', markersize=6)
    ax.set_xticks(range(len(dates)))
    ax.set_xticklabels(dates, rotation=45, ha='right', fontsize=8)
    ax.set_ylabel('Background (Cit/KO)')
    ax.set_title('Per-date Background Over Time')
    ax.axhline(np.mean(vals), color='gray', ls='--', alpha=0.5,
               label=f'Mean={np.mean(vals):.2f}')
    ax.legend(fontsize=9)
    plt.tight_layout()

    return ax

# ═══════════════════════════════════════════════════════════════════════
# 6. BINNING (ABSOLUTE, FROM BASELINE)
# ═══════════════════════════════════════════════════════════════════════

def compute_absolute_bin_edges(
    data_root: str,
    baseline_dir: str,
    channel: str = "PE-A",
    n_bins: int = 14,
    pct_lo: float = 2.0,
    pct_hi: float = 95.0,
    date_filter: list[str] = None,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    verbose: bool = True,
) -> np.ndarray:
    """
    Compute absolute log-spaced bin edges from baseline data only.

    Parameters
    ----------
    data_root : str
        Path to DataGated_npy/
    baseline_dir : str
        Condition folder name, e.g. "HALO-DRD1__dopamine__baseline"
    date_filter : list[str], optional
        If provided, only include files from these dates.

    Returns
    -------
    np.ndarray : (n_bins + 1,) array of bin edges
    """
    dirpath = os.path.join(data_root, baseline_dir)
    all_vals = []

    for f in sorted(os.listdir(dirpath)):
        if not f.endswith('.npy'):
            continue
        if date_filter:
            date_match = re.search(r'(\d{8})\.npy$', f)
            if date_match and date_match.group(1) not in date_filter:
                continue
        try:
            data = load_and_gate(os.path.join(dirpath, f), gate_thresh)
            ch_data = data['channels'].get(channel)
            if ch_data is not None:
                all_vals.append(ch_data)
        except Exception:
            continue

    if not all_vals:
        raise ValueError(f"No valid {channel} data in {dirpath}")

    pooled = np.concatenate(all_vals)
    lo = np.percentile(pooled, pct_lo)
    hi = np.percentile(pooled, pct_hi)
    edges = np.logspace(np.log10(max(lo, 1.0)), np.log10(hi), n_bins + 1)

    if verbose:
        print(f"Bin edges from {baseline_dir} ({len(all_vals)} files):")
        print(f"  {channel} range: [{lo:.1f}, {hi:.1f}]")
        print(f"  {n_bins} bins, log-spaced")

    return edges

def bin_cells(
    data: dict,
    bin_edges: np.ndarray,
    channel: str = "PE-A",
    min_cells: int = DEFAULT_MIN_CELLS,
) -> list[dict]:
    """
    Assign cells to bins and compute per-bin medians.

    Parameters
    ----------
    data : dict
        Output of load_and_gate()
    bin_edges : np.ndarray
        Absolute bin edges

    Returns
    -------
    list[dict] with one entry per valid bin:
        bin_id, bin_lo, bin_hi, bin_center, n_cells, ratio_median,
        pea_median, cit_median, ko_median
    """
    ch_data = data['channels'].get(channel)
    if ch_data is None:
        return []

    ratio = data['ratio']
    cit = data['cit']
    ko = data['ko']

    results = []
    for i in range(len(bin_edges) - 1):
        lo, hi = bin_edges[i], bin_edges[i + 1]
        mask = (ch_data >= lo) & (ch_data < hi)
        n = int(mask.sum())

        if n < min_cells:
            continue

        center = np.sqrt(lo * hi)  # geometric mean
        results.append({
            'bin_id': i,
            'bin_lo': lo,
            'bin_hi': hi,
            'bin_center': center,
            'n_cells': n,
            'ratio_median': float(np.median(ratio[mask])),
            'pea_median': float(np.median(ch_data[mask])),
            'cit_median': float(np.median(cit[mask])),
            'ko_median': float(np.median(ko[mask])),
        })

    return results

# ═══════════════════════════════════════════════════════════════════════
# 7. FULL DOSE-RESPONSE EXTRACTION (with QC built in)
# ═══════════════════════════════════════════════════════════════════════

def extract_dose_response_with_qc(
    data_root: str,
    condition_dir: str,
    bin_edges: np.ndarray,
    fsk_ceiling: float = FSK_CEILING,
    instrument_bg: float = None,
    *,
    per_bin_bg: dict = None,
    # Legacy interface (backward compat)
    backgrounds: dict = None,
    sys_max: float = None,
    # Standard options
    channel: str = "PE-A",
    pea_min: float = DEFAULT_PEA_THRESH_LOW,
    pea_max: float = DEFAULT_PEA_MAX,
    min_cells: int = DEFAULT_MIN_CELLS,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    date_filter: list[str] = None,
    filename_filter: str = None,
    verbose: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Full dose-response extraction with built-in QC.

    ★ DEFAULT: instrument-bg subtraction (preserves constitutive activity)
      y_norm = (ratio - instrument_bg) / (fsk_ceiling - instrument_bg)
      Constitutive GPCR activity is PRESERVED — visible as y_norm > 0
      at 0 nM DA for high-expression bins.

    OPTIONAL: per-bin vehicle subtraction (isolates ligand-induced signal)
      y_norm = (ratio - bg_bin_0nM) / (fsk_ceiling - instrument_bg)
      Pass per_bin_bg={bin_id: bg} to enable. Useful for analytical
      comparisons but removes constitutive activity from the figures.

    Parameters
    ----------
    data_root : str
        Path to DataGated_npy/
    condition_dir : str
        Folder name within data_root
    bin_edges : np.ndarray
        Pre-computed absolute bin edges (from baseline)
    fsk_ceiling : float
        Forskolin ceiling (default: 20.74)
    instrument_bg : float, optional
        Instrument-only background. Auto-detected per-file from batch date
        if None.
    per_bin_bg : dict, optional
        {bin_id: bg_ratio_at_0nM} from per_bin_vehicle_background().
        If provided, uses vehicle subtraction instead of instrument-bg.

    Returns
    -------
    (df_agg, df_raw) where:
      df_agg : aggregated dose-response (mean ± SEM across dates)
      df_raw : per-file per-bin data with normalization details
    """
    dirpath = os.path.join(data_root, condition_dir)

    # Determine normalization mode
    if per_bin_bg is not None:
        norm_mode = 'vehicle_subtracted'
        if verbose:
            print(f"Normalization: per-bin vehicle subtraction "
                  f"(ligand-induced only)")
            print(f"  fsk_ceiling={fsk_ceiling:.2f}, "
                  f"{len(per_bin_bg)} bin backgrounds")
    elif backgrounds is not None and sys_max is not None:
        norm_mode = 'legacy'
        bg_global = float(np.mean(list(backgrounds.values())))
        denom_legacy = sys_max - bg_global
        if denom_legacy <= 0:
            raise ValueError(
                f"sys_max ({sys_max:.2f}) <= bg_global ({bg_global:.2f})"
            )
        if verbose:
            print(f"Normalization: LEGACY global bg subtraction")
    else:
        norm_mode = 'standard'
        if verbose:
            print(f"Normalization: instrument-bg + forskolin ceiling "
                  f"(constitutive activity preserved)")
            print(f"  fsk_ceiling={fsk_ceiling:.2f}")

    # Parse files
    raw_rows = []
    npy_files = sorted(glob.glob(os.path.join(dirpath, "*.npy")))

    for fp in npy_files:
        fname = os.path.basename(fp)
        date_match = re.search(r'(\d{8})\.npy$', fname)
        date_str = date_match.group(1) if date_match else "unknown"

        if date_filter and date_str not in date_filter:
            continue
        if filename_filter and not re.search(filename_filter, fname):
            continue

        # Parse concentration from filename
        conc_match = re.search(
            r'(?:dopamine|quinpirole|skf|quindop)[_]?(0|[0-9]*\.?[0-9]+(?:e[-+]?\d+)?)',
            fname, re.IGNORECASE
        )
        if conc_match:
            try:
                conc = float(conc_match.group(1))
            except ValueError:
                conc = 0.0
        else:
            conc = 0.0

        # Load & gate
        try:
            data = load_and_gate(fp, gate_thresh)
        except Exception as e:
            if verbose:
                print(f"  SKIP {fname}: {e}")
            continue

        # Bin
        bins = bin_cells(data, bin_edges, channel=channel, min_cells=min_cells)

        # Resolve instrument bg for this file's date
        inst_bg = get_instrument_bg(batch_date=date_str, instrument_bg=instrument_bg)

        for b in bins:
            # Apply PE-A truncation
            if b['bin_center'] < pea_min or b['bin_center'] > pea_max:
                continue

            bid = b['bin_id']
            denom = fsk_ceiling - inst_bg
            if denom <= 0:
                continue

            if norm_mode == 'vehicle_subtracted':
                bg_val = per_bin_bg.get(bid, np.nan)
                if np.isnan(bg_val):
                    continue
                y_norm = (b['ratio_median'] - bg_val) / denom
            elif norm_mode == 'legacy':
                bg_val = backgrounds.get(date_str, bg_global)
                denom = denom_legacy
                y_norm = (b['ratio_median'] - bg_val) / denom
            else:
                # Standard: instrument-bg only
                bg_val = inst_bg
                y_norm = (b['ratio_median'] - inst_bg) / denom

            raw_rows.append({
                'filename': fname,
                'date': date_str,
                'conc': conc,
                'bin_id': bid,
                'bin_center': b['bin_center'],
                'n_cells': b['n_cells'],
                'ratio_median': b['ratio_median'],
                'cit_median': b['cit_median'],
                'ko_median': b['ko_median'],
                'bg_subtracted': bg_val,
                'fsk_ceiling': fsk_ceiling,
                'instrument_bg': inst_bg,
                'denom': denom,
                'y_norm': y_norm,
                'norm_method': norm_mode,
            })

    df_raw = pd.DataFrame(raw_rows)
    if df_raw.empty:
        if verbose:
            print("No data after processing!")
        return pd.DataFrame(), df_raw

    # Aggregate by (conc, bin_id) across dates
    grouped = df_raw.groupby(['conc', 'bin_id'])
    agg_rows = []
    for (conc, bin_id), grp in grouped:
        vals = grp['y_norm'].values
        n_reps = len(grp['date'].unique())

        row = {
            'conc': conc,
            'bin_id': bin_id,
            'bin_center': grp['bin_center'].iloc[0],
            'y_norm_mean': float(np.mean(vals)),
            'y_norm_sem': float(np.std(vals) / np.sqrt(len(vals))) if len(vals) > 1 else np.nan,
            'n_reps': n_reps,
            'n_files': len(vals),
            'y_norm_per_rep': list(vals),
            'dates': list(grp['date'].unique()),
        }

        # Bootstrap CI
        if len(vals) >= 2:
            rng = np.random.default_rng(42)
            boot = np.array([rng.choice(vals, len(vals), replace=True).mean()
                             for _ in range(5000)])
            row['ci_lo'] = float(np.percentile(boot, 2.5))
            row['ci_hi'] = float(np.percentile(boot, 97.5))
        else:
            row['ci_lo'] = np.nan
            row['ci_hi'] = np.nan

        agg_rows.append(row)

    df_agg = pd.DataFrame(agg_rows)

    if verbose:
        print(f"Result: {len(df_agg)} data points, "
              f"{df_agg['bin_id'].nunique()} bins, "
              f"{df_agg['conc'].nunique()} concentrations, "
              f"reps: {df_agg['n_reps'].min()}-{df_agg['n_reps'].max()}")

    return df_agg, df_raw
