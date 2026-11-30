"""
dopamine_pipeline.py — Robust loader for gated CytoFlex .npy exports.

Usage:
    from dopamine_pipeline import build_master_df
    master_df = build_master_df("data/flow_cytometry/")

Each .npy file is a structured numpy array exported after manual gating
in flow cytometry software. Filenames encode the full experimental condition:

    WellID_Receptor1_[Receptor2]_Ligand_Conc_[OtherConditions]_Date.npy

The parser handles all observed naming variants (missing R2 token, fused
ligand+conc, forskolin with/without concentration, reversed tag order,
replicate markers, siRNA dose levels, PTX conditions, etc.).
"""

import os
import re
import glob
import warnings
import numpy as np
import pandas as pd

# ═══════════════════════════════════════════════════════════════════════
# CHANNEL CONFIGURATION
# ═══════════════════════════════════════════════════════════════════════

# CytoFlex FL channel → human-readable name
CHANNEL_ALIASES = {
    "FL1-A":  "Citrine_FITC-A",   "FL1-H":  "Citrine_FITC-H",
    "FL7-A":  "KO525-A",          "FL7-H":  "KO525-H",
    "FL3-A":  "APC-A",            "FL3-H":  "APC-H",
    "FL10-A": "PE-A",             "FL10-H": "PE-H",
    "FSC-A":  "FSC-A",            "FSC-H":  "FSC-H",
    "SSC-A":  "SSC-A",            "SSC-H":  "SSC-H",
    "FSC-Width": "FSC-Width",
    "Time":   "Time",
}

# Default gating threshold for sensor channels (Citrine & KO)
DEFAULT_GATE_THRESH = 1.0

# ═══════════════════════════════════════════════════════════════════════
# FILENAME PARSER
# ═══════════════════════════════════════════════════════════════════════

_LIGANDS = {"dopamine", "quinpirole", "skf", "quindoptiter", "quindophigh"}
_WELL_RE = re.compile(r"^[A-H]\d{1,2}$", re.IGNORECASE)
_DATE_RE = re.compile(r"^\d{8}$")
_CONC_RE = re.compile(r"^(0|[0-9]*\.?[0-9]+(e[-+]?\d+)?)$", re.IGNORECASE)
_FUSED_RE = re.compile(
    r"^(dopamine|quinpirole|skf|quindoptiter|quindophigh)"
    r"(0|[0-9]*\.?[0-9]+(e[-+]?\d+)?)$",
    re.IGNORECASE,
)
_RECEPTOR_RE = re.compile(r"(DRD[1-5])", re.IGNORECASE)
_SIRNA_RE = re.compile(r"sirna[-_]?([0-9]+(?:\.[0-9]+)?)\s*(ul|u?l)?", re.IGNORECASE)
_FSK_RE = re.compile(r"forskolin[-_]?([0-9.eE+-]+)", re.IGNORECASE)
_PTX_DOSE_RE = re.compile(r"ptx[-_]?([0-9]+(?:\.[0-9]+)?)\s*(ul)?", re.IGNORECASE)
_REP_RE = re.compile(r"^rep(\d+)$", re.IGNORECASE)

def _extract_tag(token: str) -> str | None:
    """Return 'HALO' or 'SNAP' if the token carries a tag prefix."""
    up = token.upper()
    if up.startswith("HALO-"):
        return "HALO"
    if up.startswith("SNAP-"):
        return "SNAP"
    return None

def _strip_tag(token: str) -> str:
    """'HALO-DRD1' -> 'DRD1', 'SNAP-DRD2' -> 'DRD2', 'None' -> 'None'."""
    up = token.upper()
    for prefix in ("HALO-", "SNAP-"):
        if up.startswith(prefix):
            return token[len(prefix):]
    return token

def parse_filename(filepath: str) -> dict | None:
    """
    Parse a .npy filename into a metadata dictionary.

    Returns None if the filename doesn't match the expected convention.

    Output columns:
        well_id         : str   — plate well (e.g. 'A1')
        receptor_1      : str   — first receptor identity without tag (e.g. 'DRD1')
        receptor_2      : str   — second receptor or 'None'
        tag_1           : str   — surface tag on R1 ('HALO', 'SNAP', or 'None')
        tag_2           : str   — surface tag on R2 ('HALO', 'SNAP', or 'None')
        receptor_1_full : str   — original token (e.g. 'HALO-DRD1')
        receptor_2_full : str   — original token (e.g. 'SNAP-DRD2' or 'None')
        ligand          : str   — ligand name (lowercase)
        concentration   : float — ligand concentration in M (0 → 1e-11 for log)
        conc_raw        : str   — concentration as written in filename
        other_condition : str   — raw 'other' field
        ptx             : bool  — PTX treated?
        ptx_dose        : str   — PTX dose if specified (e.g. '05ul'), else 'standard'
        sirna           : bool  — Gs siRNA knockdown?
        sirna_dose      : str   — siRNA dose (e.g. '2ul'), '0' if none
        forskolin       : str   — forskolin concentration if present, else '0'
        replicate       : int   — replicate number (1 = first, 2 = rep2, etc.)
        date            : str   — experiment date YYYYMMDD
        is_kinetic      : bool  — kinetic time-course file?
        filename        : str   — basename
        filepath        : str   — full path
    """
    base = os.path.splitext(os.path.basename(filepath))[0]
    parts = base.split("_")

    if len(parts) < 4:
        return None

    # --- Well ID (first token) ---
    well = parts[0]
    if not _WELL_RE.match(well):
        return None

    # --- Date (last token) ---
    date = parts[-1]
    if not _DATE_RE.match(date):
        return None

    # --- Find ligand token ---
    lig_idx = None
    ligand = None
    conc_raw = None

    for i in range(1, len(parts) - 1):
        tok = parts[i].lower()

        # Fused: dopamine1e-4
        m = _FUSED_RE.match(tok)
        if m:
            lig_idx = i
            ligand = m.group(1).lower()
            conc_raw = m.group(2)
            break

        # Separate: dopamine _ 1e-4
        if tok in _LIGANDS:
            if i + 1 < len(parts) - 1 and _CONC_RE.match(parts[i + 1]):
                lig_idx = i
                ligand = tok
                conc_raw = parts[i + 1]
                break

    if lig_idx is None:
        return None

    # --- Receptors: tokens between well and ligand ---
    receptor_tokens = parts[1:lig_idx]

    if len(receptor_tokens) == 0:
        return None
    elif len(receptor_tokens) == 1:
        r1_full = receptor_tokens[0]
        r2_full = "None"
    else:
        r1_full = receptor_tokens[0]
        r2_full = "-".join(receptor_tokens[1:])  # handles SNAP_DRD2 → SNAP-DRD2

    r1 = _strip_tag(r1_full)
    r2 = _strip_tag(r2_full)
    tag_1 = _extract_tag(r1_full) or "None"
    tag_2 = _extract_tag(r2_full) or "None"

    # --- Concentration ---
    # Determine where conc token sits (may be same idx if fused)
    if _FUSED_RE.match(parts[lig_idx]):
        after_conc = lig_idx + 1
    else:
        after_conc = lig_idx + 2  # skip ligand + conc

    conc_num = 0.0
    if conc_raw is not None:
        try:
            conc_num = float(conc_raw)
        except ValueError:
            conc_num = 0.0

    # --- Other condition tokens (between conc and date) ---
    other_tokens = parts[after_conc:-1]
    other = "_".join(other_tokens) if other_tokens else "none"
    other_lower = other.lower()

    # --- Kinetic flag ---
    is_kinetic = "kinetic" in other_lower

    # --- Expand compound hyphenated tokens for condition parsing ---
    # e.g. "forskolin-1e-5-rep2" → sub-parts for individual condition extraction
    # We keep other_tokens as-is for the raw field, but build a flat list
    # of atomic condition fragments for parsing.
    _condition_parts = []
    for tok in other_tokens:
        # First split on '+' to handle compound conditions like "PTX+forskolin"
        plus_parts = tok.split("+")
        for plus_tok in plus_parts:
            # Split on hyphens, but keep negative exponents together
            # "forskolin-1e-5-rep2" → ["forskolin", "1e-5", "rep2"]
            # "PTX-plus"            → ["PTX", "plus"]
            # "siRNA-2ul"           → ["siRNA", "2ul"]
            # Strategy: split on '-', then re-join fragments that are part of
            # scientific notation (e.g. '1e' + '5' → '1e-5')
            raw_parts = plus_tok.split("-")
            merged = []
            i = 0
            while i < len(raw_parts):
                p = raw_parts[i]
                # Check if this fragment ends with 'e' and next is a number
                # (handles 1e-5 split into '1e' and '5')
                if (i + 1 < len(raw_parts)
                        and re.match(r".*\d+e$", p, re.IGNORECASE)
                        and re.match(r"^\d+", raw_parts[i + 1])):
                    merged.append(f"{p}-{raw_parts[i+1]}")
                    i += 2
                else:
                    merged.append(p)
                    i += 1
            _condition_parts.extend(merged)

    # --- Replicate ---
    replicate = 1
    for part in _condition_parts:
        m = _REP_RE.match(part)
        if m:
            replicate = int(m.group(1))
            break

    # --- PTX ---
    ptx = False
    ptx_dose = "0"
    for i_p, part in enumerate(_condition_parts):
        p_l = part.lower()
        # Handle exact "ptx" token
        if p_l == "ptx":
            # Check if next part is a dose like "05ul", "2ul", "0ul", or "plus"
            next_p = _condition_parts[i_p + 1].lower() if i_p + 1 < len(_condition_parts) else ""
            m = re.match(r"^([0-9]+(?:\.[0-9]+)?)\s*(ul)?$", next_p)
            if next_p == "plus":
                ptx = True
                ptx_dose = "plus"
            elif m:
                dose_val = m.group(1)
                if dose_val in ("0", "00", "0.0"):
                    ptx = False
                    ptx_dose = "0"
                else:
                    ptx = True
                    ptx_dose = f"{dose_val}ul"
            else:
                ptx = True
                ptx_dose = "standard"
            break
        # Handle fused "ptxNUMBER" tokens (e.g. "ptx0.03", "ptx0.1")
        fused_m = re.match(r"^ptx([0-9]+(?:\.[0-9]+)?)\s*(ul)?$", p_l)
        if fused_m:
            dose_val = fused_m.group(1)
            if dose_val in ("0", "00", "0.0"):
                ptx = False
                ptx_dose = "0"
            else:
                ptx = True
                ptx_dose = f"{dose_val}"
            break

    # --- siRNA ---
    sirna = False
    sirna_dose = "0"
    for i_p, part in enumerate(_condition_parts):
        p_l = part.lower()
        if p_l == "sirna":
            next_p = _condition_parts[i_p + 1].lower() if i_p + 1 < len(_condition_parts) else ""
            m = re.match(r"^([0-9]+(?:\.[0-9]+)?)\s*ul(?:(\d+x))?$", next_p)
            if m:
                dose_val = m.group(1)
                multiplier = m.group(2)  # e.g. "10x" or None
                if dose_val in ("0", "00", "0.0"):
                    sirna = False
                    sirna_dose = "0"
                else:
                    sirna = True
                    # Compute effective dose: 10x means 10x diluted
                    # e.g. 0.25ul10x = 0.25/10 = 0.025ul effective
                    if multiplier:
                        dilution = int(multiplier.replace("x", ""))
                        effective = float(dose_val) / dilution
                        # Format nicely: drop trailing .0
                        sirna_dose = f"{effective:g}ul"
                    else:
                        sirna_dose = f"{dose_val}ul"
            else:
                # Also try bare number without "ul"
                m2 = re.match(r"^([0-9]+(?:\.[0-9]+)?)$", next_p)
                if m2:
                    dose_val = m2.group(1)
                    if dose_val in ("0", "00", "0.0"):
                        sirna = False
                        sirna_dose = "0"
                    else:
                        sirna = True
                        sirna_dose = f"{dose_val}ul"
                else:
                    sirna = True
                    sirna_dose = "unknown"
            break

    # --- Forskolin ---
    forskolin = "0"
    for i_p, part in enumerate(_condition_parts):
        p_l = part.lower()
        if p_l == "forskolin":
            # Look at next part for concentration
            next_p = _condition_parts[i_p + 1] if i_p + 1 < len(_condition_parts) else ""
            if _CONC_RE.match(next_p):
                forskolin = next_p
            else:
                forskolin = "yes"  # forskolin present but no dose specified
            break
    # Also handle forskolin_1e-5 as two separate other_tokens (underscore-split)
    if forskolin == "0":
        for i_tok, tok in enumerate(other_tokens):
            if tok.lower() == "forskolin" and i_tok + 1 < len(other_tokens):
                next_tok = other_tokens[i_tok + 1]
                if _CONC_RE.match(next_tok):
                    forskolin = next_tok
                    break

    return {
        "well_id":          well,
        "receptor_1":       r1,
        "receptor_2":       r2,
        "tag_1":            tag_1,
        "tag_2":            tag_2,
        "receptor_1_full":  r1_full,
        "receptor_2_full":  r2_full,
        "ligand":           ligand,
        "concentration":    conc_num,
        "conc_raw":         conc_raw or "0",
        "other_condition":  other,
        "ptx":              ptx,
        "ptx_dose":         ptx_dose,
        "sirna":            sirna,
        "sirna_dose":       sirna_dose,
        "forskolin":        forskolin,
        "replicate":        replicate,
        "date":             date,
        "is_kinetic":       is_kinetic,
        "filename":         os.path.basename(filepath),
        "filepath":         filepath,
    }

# ═══════════════════════════════════════════════════════════════════════
# NPY LOADER
# ═══════════════════════════════════════════════════════════════════════

def _load_npy(filepath: str) -> pd.DataFrame:
    """Load a .npy file robustly into a DataFrame."""
    arr = np.load(filepath, allow_pickle=True)

    # Structured ndarray (the standard case for CytoFlex exports)
    if isinstance(arr, np.ndarray) and arr.dtype.names:
        return pd.DataFrame.from_records(arr)

    # Object-wrapped (pickled dict, DataFrame, etc.)
    if isinstance(arr, np.ndarray) and arr.dtype == object:
        obj = arr.item() if arr.size == 1 else arr
        if isinstance(obj, dict):
            for key in ("df", "data", "events"):
                payload = obj.get(key)
                if isinstance(payload, pd.DataFrame):
                    return payload.reset_index(drop=True)
                if isinstance(payload, np.ndarray) and payload.dtype.names:
                    return pd.DataFrame.from_records(payload)
            return pd.DataFrame(obj)
        if isinstance(obj, pd.DataFrame):
            return obj.reset_index(drop=True)

    # Plain 2D array (no column names)
    return pd.DataFrame(arr)

# ═══════════════════════════════════════════════════════════════════════
# MASTER BUILDER
# ═══════════════════════════════════════════════════════════════════════

def build_master_df(
    npy_dir: str,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    exclude_kinetic: bool = True,
    recursive: bool = True,
    file_filter: callable = None,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Scan a directory for .npy files, parse filenames, load + gate data,
    and return a single concatenated DataFrame.

    Parameters
    ----------
    npy_dir : str
        Path to directory containing .npy files.
    file_filter : callable(meta) -> bool, optional
        If provided, only files whose parsed metadata passes this function
        are loaded. Avoids OOM when you only need a subset of the dataset.
        Same interface as the filter used in compute_bin_edges / build_binned_df.
    gate_thresh : float
        Minimum Citrine and KO525 value to keep a cell (sensor-positive gate).
    exclude_kinetic : bool
        If True, skip files with 'kinetic' in the name.
    recursive : bool
        If True, also search subdirectories.
    verbose : bool
        Print summary statistics.

    Returns
    -------
    pd.DataFrame
        Single-cell data with metadata columns attached.
    """
    # Discover files
    pattern = os.path.join(npy_dir, "**", "*.npy") if recursive else os.path.join(npy_dir, "*.npy")
    all_files = sorted(glob.glob(pattern, recursive=recursive))

    if not all_files:
        # Fallback: non-recursive
        all_files = sorted(glob.glob(os.path.join(npy_dir, "*.npy")))

    records = []
    stats = {"total": len(all_files), "skipped_kinetic": 0,
             "skipped_parse": [], "skipped_load": [],
             "skipped_empty_gate": 0, "loaded": 0, "cells": 0}

    for fp in all_files:
        fn = os.path.basename(fp)

        # Skip kinetic
        if exclude_kinetic and "kinetic" in fn.lower():
            stats["skipped_kinetic"] += 1
            continue

        # Parse
        meta = parse_filename(fp)
        if meta is None:
            stats["skipped_parse"].append(fn)
            continue

        # Apply optional file filter
        if file_filter is not None and not file_filter(meta):
            continue

        # Load
        try:
            df = _load_npy(fp)
        except Exception as e:
            stats["skipped_load"].append(f"{fn}: {e}")
            continue

        # Rename channels
        df = df.rename(columns=CHANNEL_ALIASES, errors="ignore")

        # Gate on sensor expression
        cit_col, ko_col = "Citrine_FITC-A", "KO525-A"
        if cit_col in df.columns and ko_col in df.columns:
            cit = pd.to_numeric(df[cit_col], errors="coerce")
            ko = pd.to_numeric(df[ko_col], errors="coerce")
            mask = (cit > gate_thresh) & (ko > gate_thresh)
            df = df.loc[mask].copy()

            if df.empty:
                stats["skipped_empty_gate"] += 1
                continue

            df["ratio"] = cit.loc[mask].values / ko.loc[mask].values

        # Attach metadata
        for key, val in meta.items():
            df[key] = val

        records.append(df)
        stats["loaded"] += 1
        stats["cells"] += len(df)

    # Concatenate
    master = pd.concat(records, ignore_index=True) if records else pd.DataFrame()

    if verbose:
        print(f"Files found:          {stats['total']}")
        print(f"  Loaded:             {stats['loaded']}")
        print(f"  Skipped (kinetic):  {stats['skipped_kinetic']}")
        print(f"  Skipped (parse):    {len(stats['skipped_parse'])}")
        print(f"  Skipped (load):     {len(stats['skipped_load'])}")
        print(f"  Skipped (empty):    {stats['skipped_empty_gate']}")
        print(f"Total cells:          {stats['cells']:,}")
        print(f"DataFrame shape:      {master.shape}")

        if stats["skipped_parse"]:
            print(f"\nUnparseable files:")
            for f in stats["skipped_parse"][:20]:
                print(f"  {f}")

        if stats["skipped_load"]:
            print(f"\nLoad errors:")
            for f in stats["skipped_load"][:10]:
                print(f"  {f}")

    return master

# ═══════════════════════════════════════════════════════════════════════
# CONVENIENCE: quick metadata-only scan (no data loading)
# ═══════════════════════════════════════════════════════════════════════

def _extract_channels(fp: str, gate_thresh: float):
    """
    Load one .npy file, apply the sensor gate, and return channel arrays.

    Returns (cit_g, ko_g, ratio, renamed_dict) or raises on failure.
    cit_g / ko_g / ratio are already gated (gate_thresh applied).
    """
    arr = np.load(fp, allow_pickle=True)
    if not arr.dtype.names:
        raise ValueError("not a structured array")

    col_map = {name: arr[name] for name in arr.dtype.names}
    renamed = {}
    for orig, alias in CHANNEL_ALIASES.items():
        if orig in col_map:
            renamed[alias] = col_map[orig]
    for name in arr.dtype.names:
        alias = CHANNEL_ALIASES.get(name, name)
        if alias not in renamed:
            renamed[alias] = col_map[name]

    cit = renamed.get("Citrine_FITC-A")
    ko  = renamed.get("KO525-A")
    if cit is None or ko is None:
        raise ValueError("missing Citrine or KO channel")

    mask = (cit > gate_thresh) & (ko > gate_thresh)
    if mask.sum() == 0:
        raise ValueError("no cells pass gate")

    cit_g = cit[mask]
    ko_g  = ko[mask]
    ratio = cit_g / ko_g
    renamed_gated = {k: v[mask] for k, v in renamed.items()}
    return cit_g, ko_g, ratio, renamed_gated

def _summarise_cells(meta, cit_g, ko_g, ratio, renamed_gated, quantiles,
                     expression_bin=None, expr_lo=None, expr_hi=None,
                     expr_median=None):
    """Build one summary row dict from already-gated cell arrays."""
    row = dict(meta)

    if expression_bin is not None:
        row["expression_bin"]      = expression_bin
        row["expression_pct_lo"]   = float(expr_lo)
        row["expression_pct_hi"]   = float(expr_hi)
        row["expression_median"]   = float(expr_median)

    row["n_cells"]       = len(ratio)
    row["ratio_median"]  = float(np.median(ratio))
    row["ratio_mean"]    = float(np.mean(ratio))
    row["ratio_std"]     = float(np.std(ratio))

    for q in quantiles:
        row[f"ratio_q{int(q * 100):02d}"] = float(np.quantile(ratio, q))

    row["citrine_median"] = float(np.median(cit_g))
    row["ko_median"]      = float(np.median(ko_g))

    for ch in ("PE-A", "APC-A"):
        arr_ch = renamed_gated.get(ch)
        if arr_ch is not None:
            row[ch.lower().replace("-", "_") + "_median"] = float(np.median(arr_ch))

    return row

def build_summary_df(
    npy_dir: str,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    exclude_kinetic: bool = True,
    recursive: bool = True,
    quantiles: tuple[float, ...] = (0.10, 0.25, 0.50, 0.75, 0.90),
    expression_bins: int = 1,
    expression_channel: str = "auto",
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Memory-efficient loader. Computes per-file summary statistics.

    Parameters
    ----------
    expression_bins : int
        Number of expression-level bins per file (default 1 = no binning).

        When > 1, cells within each file are sorted by receptor expression
        (Citrine for HALO-tagged receptor, KO525 for SNAP-tagged) and split
        into `expression_bins` equal-quantile slices. Each slice becomes its
        own row, enabling 2D heatmaps of signal vs (receptor level × ligand).

        e.g. expression_bins=50 gives a continuous heatmap like the one in
        the screenshot, with 50 × n_files rows total.

    expression_channel : str
        Which channel to use as the expression axis when binning.
        "auto"     → Citrine for HALO-tagged receptor, KO525 for SNAP-tagged
        "citrine"  → always Citrine_FITC-A
        "ko"       → always KO525-A

    Output columns (expression_bins == 1)
    --------------------------------------
      All parsed metadata columns, plus:
      n_cells, ratio_median, ratio_mean, ratio_std, ratio_qXX,
      citrine_median, ko_median, pe_a_median, apc_a_median

    Additional columns when expression_bins > 1
    ---------------------------------------------
      expression_bin      : bin index (0 = lowest expression)
      expression_pct_lo   : lower percentile boundary of this bin (0–1)
      expression_pct_hi   : upper percentile boundary
      expression_median   : median expression value in this bin (raw channel units)
    """
    pattern = os.path.join(npy_dir, "**", "*.npy") if recursive else os.path.join(npy_dir, "*.npy")
    all_files = sorted(glob.glob(pattern, recursive=recursive))
    if not all_files:
        all_files = sorted(glob.glob(os.path.join(npy_dir, "*.npy")))

    rows = []
    stats = {"total": len(all_files), "skipped_kinetic": 0,
             "skipped_parse": [], "skipped_load": [],
             "skipped_empty_gate": 0, "loaded": 0}

    bin_edges = np.linspace(0.0, 1.0, expression_bins + 1)  # percentile edges

    for fp in all_files:
        fn = os.path.basename(fp)

        if exclude_kinetic and "kinetic" in fn.lower():
            stats["skipped_kinetic"] += 1
            continue

        meta = parse_filename(fp)
        if meta is None:
            stats["skipped_parse"].append(fn)
            continue

        try:
            cit_g, ko_g, ratio, renamed_gated = _extract_channels(fp, gate_thresh)
        except ValueError as e:
            if "no cells" in str(e):
                stats["skipped_empty_gate"] += 1
            else:
                stats["skipped_load"].append(f"{fn}: {e}")
            continue
        except Exception as e:
            stats["skipped_load"].append(f"{fn}: {e}")
            continue

        if expression_bins <= 1:
            # ── Single-row mode ──────────────────────────────────────────
            rows.append(_summarise_cells(meta, cit_g, ko_g, ratio, renamed_gated, quantiles))
            stats["loaded"] += 1

        else:
            # ── Expression-binned mode ───────────────────────────────────
            # Choose which channel drives the expression axis
            if expression_channel == "auto":
                expr_vals = cit_g if meta["tag_1"] == "HALO" else ko_g
            elif expression_channel == "ko":
                expr_vals = ko_g
            else:
                expr_vals = cit_g

            # Compute bin boundaries in raw channel units
            raw_edges = np.quantile(expr_vals, bin_edges)

            for b in range(expression_bins):
                lo_pct = bin_edges[b]
                hi_pct = bin_edges[b + 1]
                lo_val = raw_edges[b]
                hi_val = raw_edges[b + 1]

                # Include upper edge only in the last bin
                if b < expression_bins - 1:
                    sel = (expr_vals >= lo_val) & (expr_vals < hi_val)
                else:
                    sel = expr_vals >= lo_val

                if sel.sum() == 0:
                    continue

                rows.append(_summarise_cells(
                    meta,
                    cit_g[sel], ko_g[sel], ratio[sel],
                    {k: v[sel] for k, v in renamed_gated.items()},
                    quantiles,
                    expression_bin=b,
                    expr_lo=lo_pct,
                    expr_hi=hi_pct,
                    expr_median=float(np.median(expr_vals[sel])),
                ))

            stats["loaded"] += 1

    summary = pd.DataFrame(rows)

    if verbose:
        print(f"Files found:          {stats['total']}")
        print(f"  Loaded:             {stats['loaded']}")
        print(f"  Skipped (kinetic):  {stats['skipped_kinetic']}")
        print(f"  Skipped (parse):    {len(stats['skipped_parse'])}")
        print(f"  Skipped (load):     {len(stats['skipped_load'])}")
        print(f"  Skipped (empty):    {stats['skipped_empty_gate']}")
        if expression_bins > 1:
            print(f"  Expression bins:    {expression_bins}")
        print(f"Summary shape:        {summary.shape}")

        if stats["skipped_parse"]:
            print(f"\nUnparseable files:")
            for f in stats["skipped_parse"][:20]:
                print(f"  {f}")

    return summary

# ═══════════════════════════════════════════════════════════════════════
# ABSOLUTE-BINNED BUILDER (for cross-replicate heatmaps)
# ═══════════════════════════════════════════════════════════════════════

def _collect_files(npy_dir, exclude_kinetic=True, recursive=True, file_filter=None):
    """Return list of (filepath, meta) for files matching the filter."""
    pattern = os.path.join(npy_dir, "**", "*.npy") if recursive else os.path.join(npy_dir, "*.npy")
    all_files = sorted(glob.glob(pattern, recursive=recursive))

    results = []
    for fp in all_files:
        fn = os.path.basename(fp)
        if exclude_kinetic and "kinetic" in fn.lower():
            continue
        meta = parse_filename(fp)
        if meta is None:
            continue
        if file_filter is not None and not file_filter(meta):
            continue
        results.append((fp, meta))
    return results

def compute_bin_edges(
    npy_dir: str,
    channel: str = "PE-A",
    n_bins: int = 50,
    gate_thresh: float = DEFAULT_GATE_THRESH,
    pct_lo: float = 1.0,
    pct_hi: float = 99.0,
    spacing: str = "log",
    file_filter: callable = None,
    exclude_kinetic: bool = True,
    recursive: bool = True,
    verbose: bool = True,
) -> np.ndarray:
    """
    Scan files and compute global bin edges for an arbitrary channel.

    Pass a `file_filter` function to select only the files you want
    (e.g., only HALO-DRD1 baseline dopamine titrations).

    Parameters
    ----------
    channel : str
        Channel name after alias mapping (e.g. "PE-A", "APC-A",
        "Citrine_FITC-A", "KO525-A").
    n_bins : int
        Number of bins.
    pct_lo, pct_hi : float
        Percentiles (0–100) to clip the range. Avoids outliers
        dominating the edges.
    spacing : str
        "log" for log-spaced bins (typical for fluorescence),
        "linear" for uniform spacing.
    file_filter : callable(meta) -> bool
        Function that receives a parsed metadata dict and returns True
        to include that file.

    Returns
    -------
    np.ndarray of shape (n_bins + 1,) — the bin edges.
    """
    file_list = _collect_files(npy_dir, exclude_kinetic, recursive, file_filter)
    if verbose:
        print(f"Computing bin edges from {len(file_list)} files on channel '{channel}'...")

    # First pass: collect global min/max percentiles
    all_vals = []
    for fp, meta in file_list:
        try:
            _, _, _, renamed = _extract_channels(fp, gate_thresh)
            ch_vals = renamed.get(channel)
            if ch_vals is not None and len(ch_vals) > 0:
                # Sample to keep memory bounded (10K cells per file is plenty)
                if len(ch_vals) > 10000:
                    idx = np.random.default_rng(42).choice(len(ch_vals), 10000, replace=False)
                    ch_vals = ch_vals[idx]
                all_vals.append(ch_vals)
        except Exception:
            continue

    if not all_vals:
        raise ValueError(f"No data found for channel '{channel}' in filtered files")

    pooled = np.concatenate(all_vals)
    lo_val = np.percentile(pooled, pct_lo)
    hi_val = np.percentile(pooled, pct_hi)

    if verbose:
        print(f"  Sampled {len(pooled):,} cells")
        print(f"  Range [{pct_lo}–{pct_hi} pct]: {lo_val:.0f} – {hi_val:.0f}")

    if spacing == "log":
        lo_val = max(lo_val, 1.0)  # avoid log(0)
        edges = np.logspace(np.log10(lo_val), np.log10(hi_val), n_bins + 1)
    else:
        edges = np.linspace(lo_val, hi_val, n_bins + 1)

    return edges

def build_binned_df(
    npy_dir: str,
    bin_edges: np.ndarray,
    bin_channel: str = "PE-A",
    gate_thresh: float = DEFAULT_GATE_THRESH,
    quantiles: tuple[float, ...] = (0.10, 0.25, 0.50, 0.75, 0.90),
    file_filter: callable = None,
    exclude_kinetic: bool = True,
    recursive: bool = True,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Bin cells by absolute channel values using pre-computed edges.

    Unlike the quantile-based mode in build_summary_df, this uses the
    same bin boundaries across all files, so results are directly
    comparable across replicates and can be averaged.

    Parameters
    ----------
    bin_edges : np.ndarray
        Bin edges from compute_bin_edges(). Shape (n_bins + 1,).
    bin_channel : str
        Channel to bin on (must match what was used in compute_bin_edges).
    file_filter : callable(meta) -> bool
        Optional filter to select specific files.

    Output columns
    ---------------
    All parsed metadata columns, plus:
      expression_bin      : int, bin index (0 = lowest expression)
      expression_lo       : float, lower edge of this bin (channel units)
      expression_hi       : float, upper edge of this bin (channel units)
      expression_center   : float, geometric mean of bin edges (for plotting)
      expression_median   : float, median channel value in this bin
      n_cells             : int
      ratio_median, ratio_mean, ratio_std, ratio_qXX
      citrine_median, ko_median, pe_a_median, apc_a_median
    """
    file_list = _collect_files(npy_dir, exclude_kinetic, recursive, file_filter)
    n_bins = len(bin_edges) - 1

    rows = []
    stats = {"loaded": 0, "skipped": 0, "empty_bins": 0}

    for fp, meta in file_list:
        try:
            cit_g, ko_g, ratio, renamed_gated = _extract_channels(fp, gate_thresh)
        except Exception:
            stats["skipped"] += 1
            continue

        ch_vals = renamed_gated.get(bin_channel)
        if ch_vals is None:
            stats["skipped"] += 1
            continue

        for b in range(n_bins):
            lo_val = bin_edges[b]
            hi_val = bin_edges[b + 1]

            if b < n_bins - 1:
                sel = (ch_vals >= lo_val) & (ch_vals < hi_val)
            else:
                sel = ch_vals >= lo_val  # include upper tail

            if sel.sum() == 0:
                stats["empty_bins"] += 1
                continue

            row = _summarise_cells(
                meta,
                cit_g[sel], ko_g[sel], ratio[sel],
                {k: v[sel] for k, v in renamed_gated.items()},
                quantiles,
                expression_bin=b,
                expr_lo=lo_val,
                expr_hi=hi_val,
                expr_median=float(np.median(ch_vals[sel])),
            )
            # Add bin geometry for plotting
            row["expression_lo"] = float(lo_val)
            row["expression_hi"] = float(hi_val)
            row["expression_center"] = float(np.sqrt(lo_val * hi_val))

            rows.append(row)

        stats["loaded"] += 1

    result = pd.DataFrame(rows)

    if verbose:
        print(f"Files processed:      {stats['loaded']}")
        print(f"  Skipped:            {stats['skipped']}")
        print(f"  Empty bins:         {stats['empty_bins']}")
        print(f"  Result shape:       {result.shape}")

    return result

# ═══════════════════════════════════════════════════════════════════════
# CONVENIENCE: quick metadata-only scan (no data loading)
# ═══════════════════════════════════════════════════════════════════════

def scan_metadata(npy_dir: str, exclude_kinetic: bool = True, recursive: bool = True) -> pd.DataFrame:
    """
    Parse all filenames without loading any data — useful for quickly
    inspecting what conditions exist.
    """
    pattern = os.path.join(npy_dir, "**", "*.npy") if recursive else os.path.join(npy_dir, "*.npy")
    all_files = sorted(glob.glob(pattern, recursive=recursive))

    rows = []
    for fp in all_files:
        fn = os.path.basename(fp)
        if exclude_kinetic and "kinetic" in fn.lower():
            continue
        meta = parse_filename(fp)
        if meta is not None:
            rows.append(meta)

    return pd.DataFrame(rows)
