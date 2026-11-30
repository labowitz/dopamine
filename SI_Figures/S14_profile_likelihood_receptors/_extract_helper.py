"""Helper module — `extract_from_datagated` and dependencies, mirroring
cell 9 of `Fig2_4a_all_receptors.ipynb` so the sensitivity script
re-uses the same data extraction pipeline.

Cleaned up vs. the notebook copy: takes `data_root` as a parameter
(rather than reading a module-level `DATA_ROOT`), lazy-initialises the
reporter-floor constants, and avoids print spam at import.
"""

import os
import re
import glob
import sys
from pathlib import Path
import numpy as np
import pandas as pd

_THIS = Path(__file__).resolve().parent
_PROJ = _THIS.parent.parent  # sensitivity → Fig2_4 → root
sys.path.insert(0, str(_PROJ / "_shared"))
sys.path.insert(0, str(_PROJ / "_shared" / "src"))
import qc_diagnostics as qc  # noqa: E402

# === Constants pulled from the canonical qc module ==========================
FSK_CEILING = qc.FSK_CEILING                # ≈ 20.74
BATCH_CUTOFF = qc.BATCH_CUTOFF_DATE          # 20260214

# === DataGated condition dirs and dates (cells 4 & 9) ========================
CONDITION_DIRS = {
    "DRD1": "HALO-DRD1__dopamine__baseline",
    "DRD5": "HALO-DRD5__dopamine__baseline",
    "DRD2": "HALO-DRD2__dopamine__forskolin",
    "DRD3": "HALO-DRD3__dopamine__forskolin",
    "DRD4": "HALO-DRD4__dopamine__forskolin",
}

DATES = {
    "DRD1": ["20260206", "20260207", "20260209", "20260210"],
    "DRD5": ["20260206", "20260207", "20260209", "20260210"],
    "DRD2": ["20260206", "20260208", "20260227", "20260302", "20260331"],
    "DRD3": ["20260209", "20260210"],
    "DRD4": ["20260209", "20260227", "20260302"],
}

# === Reporter-floor measurement (cell 6) =====================================
def measure_reporter_floor(data_root, pea_thresh=660, min_cells=50):
    """Measure reporter floor from siGNAS 0-DA low-PE-A cells, per batch.

    Returns (REPORTER_BG_OLD, REPORTER_BG_NEW, bg_old_list, bg_new_list).
    """
    signas_dir = os.path.join(data_root, "HALO-DRD1__dopamine__siGNAS")
    bg_old, bg_new = [], []

    for fp in sorted(glob.glob(os.path.join(signas_dir, "*.npy"))):
        fname = os.path.basename(fp)
        if "siGNAS-2ul" not in fname or "_dopamine_0_" not in fname:
            continue
        m = re.search(r"(\d{8})\.npy$", fname)
        if not m:
            continue
        date_int = int(m.group(1))

        try:
            data = qc.load_and_gate(fp)
        except Exception:
            continue
        pea = data["channels"]["PE-A"]
        ratio = data["ratio"]
        low_mask = pea < pea_thresh
        if low_mask.sum() >= min_cells:
            bg_val = float(np.median(ratio[low_mask]))
            if date_int <= BATCH_CUTOFF:
                bg_old.append((m.group(1), bg_val))
            else:
                bg_new.append((m.group(1), bg_val))

    bg_old_mean = float(np.mean([v for _, v in bg_old])) if bg_old else 1.0
    bg_new_mean = float(np.mean([v for _, v in bg_new])) if bg_new else 1.0
    return bg_old_mean, bg_new_mean, bg_old, bg_new

# === Per-bin contamination from None/None controls (cell 9) ==================
def _estimate_contamination_clean(data_root, condition_dir, bin_edges, verbose=True):
    """Estimate per-bin contamination from None/None PE-A distribution.
    Uses control__PBS for baseline (Gs) and control__forskolin for
    forskolin (Gi/o) conditions.
    """
    is_forskolin = "forskolin" in condition_dir
    ctrl_dir = "control__forskolin" if is_forskolin else "control__PBS"
    ctrl_path = os.path.join(data_root, ctrl_dir)

    none_pea = []
    for fp in sorted(glob.glob(os.path.join(ctrl_path, "*.npy"))):
        data = qc.load_and_gate(fp)
        pea = data["channels"]["PE-A"]
        none_pea.append(pea[pea > 1.0])

    if not none_pea:
        if verbose:
            print(f"  Contamination: no None/None files in {ctrl_dir}")
        return {}
    none_pool = np.concatenate(none_pea)

    rec_pea = []
    rec_path = os.path.join(data_root, condition_dir)
    for fp in sorted(glob.glob(os.path.join(rec_path, "*.npy"))):
        data = qc.load_and_gate(fp)
        pea = data["channels"]["PE-A"]
        rec_pea.append(pea[pea > 1.0])
    if not rec_pea:
        return {}
    rec_pool = np.concatenate(rec_pea)

    none_counts = np.histogram(none_pool, bins=bin_edges)[0].astype(float)
    rec_counts = np.histogram(rec_pool, bins=bin_edges)[0].astype(float)
    none_frac = none_counts / none_counts.sum() if none_counts.sum() > 0 else none_counts
    rec_frac = rec_counts / rec_counts.sum() if rec_counts.sum() > 0 else rec_counts

    low_bins = [
        i for i in range(len(bin_edges) - 1)
        if np.sqrt(bin_edges[i] * bin_edges[i + 1]) < 100
    ]
    if low_bins and all(none_frac[i] > 0 for i in low_bins):
        alpha = float(np.mean([rec_frac[i] / none_frac[i] for i in low_bins]))
    else:
        alpha = 1.0

    contam = {}
    for i in range(len(bin_edges) - 1):
        if rec_frac[i] > 0 and none_frac[i] > 0:
            contam[i] = min(alpha * none_frac[i] / rec_frac[i], 1.0)
        else:
            contam[i] = 0.0
    return contam

# === Main extractor (cell 9) =================================================
def extract_from_datagated(
    data_root, condition_dir, dates,
    *,
    n_bins=14, pe_a_thresh=120.0, min_cells=200,
    fsk_ceiling=FSK_CEILING,
    reporter_bg_old=None, reporter_bg_new=None,
    apply_perdate_rescale=False,
    verbose=True,
):
    """Extract normalized dose-response from a DataGated_npy condition folder.

    Reporter-floor normalization:
        y_norm = (ratio - reporter_bg[batch]) / (fsk_ceiling - reporter_bg[batch])

    If `reporter_bg_old`/`reporter_bg_new` are not given, they are measured
    from siGNAS 0-DA low-PE-A cells in `data_root`.
    """
    if reporter_bg_old is None or reporter_bg_new is None:
        rbg_o, rbg_n, _, _ = measure_reporter_floor(data_root)
        reporter_bg_old = reporter_bg_old if reporter_bg_old is not None else rbg_o
        reporter_bg_new = reporter_bg_new if reporter_bg_new is not None else rbg_n

    def reporter_bg_for_date(date_str):
        return reporter_bg_old if int(date_str) <= BATCH_CUTOFF else reporter_bg_new

    dirpath = os.path.join(data_root, condition_dir)

    # Step 1 — bin edges
    bin_edges = qc.compute_absolute_bin_edges(
        data_root, condition_dir,
        n_bins=n_bins, date_filter=dates, verbose=verbose,
    )

    # Step 2 — load, gate, bin, normalize per file
    raw_rows, qc_summary = [], []
    for fp in sorted(glob.glob(os.path.join(dirpath, "*.npy"))):
        fname = os.path.basename(fp)
        m = re.search(r"(\d{8})\.npy$", fname)
        date_str = m.group(1) if m else "unknown"
        if date_str not in dates:
            continue

        cm = re.search(
            r"(?:dopamine|quinpirole|skf|quindop)[_]?(0|[0-9]*\.?[0-9]+(?:e[-+]?\d+)?)",
            fname, re.IGNORECASE,
        )
        conc = float(cm.group(1)) if cm else 0.0

        try:
            data = qc.load_and_gate(fp)
        except Exception as e:
            if verbose:
                print(f"  SKIP {fname}: {e}")
            continue

        qc_summary.append({
            "filename": fname, "date": date_str, "conc": conc,
            "n_total": data["n_total"], "n_gated": data["n_gated"],
            "gate_frac": data["gate_frac"],
        })

        bg = reporter_bg_for_date(date_str)
        denom = fsk_ceiling - bg

        bins = qc.bin_cells(data, bin_edges, min_cells=min_cells)
        for b in bins:
            if b["bin_center"] < pe_a_thresh:
                continue
            y_norm = (b["ratio_median"] - bg) / denom
            raw_rows.append({
                "date": date_str, "conc": conc,
                "bin_id": b["bin_id"], "bin_center": b["bin_center"],
                "pea_median": b["pea_median"], "n_cells": b["n_cells"],
                "ratio_median_raw": b["ratio_median"],
                "reporter_bg": bg, "denom": denom, "ratio_norm": y_norm,
            })

    df_raw = pd.DataFrame(raw_rows)
    df_qc = pd.DataFrame(qc_summary)

    # Step 2.5 — optional per-date rescale (DRD2/DRD4)
    if apply_perdate_rescale and not df_raw.empty:
        anchor_bin = int(df_raw["bin_id"].min())
        anchors, drifts = {}, {}
        for date_str, dgrp in df_raw.groupby("date"):
            pos = dgrp[(dgrp["bin_id"] == anchor_bin) & (dgrp["conc"] > 0)]
            zer = dgrp[(dgrp["bin_id"] == anchor_bin) & (dgrp["conc"] == 0)]
            anchors[date_str] = (
                float(np.nanmedian(pos["ratio_norm"])) if len(pos) else 1.0
            )
            drifts[date_str] = (
                float(np.nanmedian(zer["ratio_norm"]))
                if len(zer) else anchors[date_str]
            )
        df_raw["anchor_d"] = df_raw["date"].map(anchors)
        df_raw["drift_d"] = df_raw["date"].map(drifts)
        scale = np.where(
            df_raw["conc"].values > 0,
            df_raw["anchor_d"].values, df_raw["drift_d"].values,
        )
        df_raw["ratio_norm_unscaled"] = df_raw["ratio_norm"].values
        df_raw["ratio_norm"] = df_raw["ratio_norm"].values / scale

    if df_raw.empty:
        if verbose:
            print(f"No data for {condition_dir}!")
        return pd.DataFrame(), {}

    # Step 3 — aggregate across replicates (dates)
    rng = np.random.default_rng(42)
    agg_rows = []
    for (conc, bid), grp in df_raw.groupby(["conc", "bin_id"]):
        vals = grp["ratio_norm"].values
        n_reps = len(grp["date"].unique())
        if n_reps < 2:
            continue
        boot = np.array([
            rng.choice(vals, len(vals), replace=True).mean() for _ in range(2_000)
        ])
        agg_rows.append({
            "conc": conc, "bin_id": int(bid),
            "response_mean": float(np.mean(vals)),
            "response_sem": float(np.std(vals) / np.sqrt(len(vals))),
            "n_reps": n_reps,
            "expr_center": grp["bin_center"].iloc[0],
            "expr_median": grp["pea_median"].median(),
            "ci_lo": float(np.percentile(boot, 2.5)),
            "ci_hi": float(np.percentile(boot, 97.5)),
        })
    df_agg = pd.DataFrame(agg_rows)

    if df_agg.empty:
        if verbose:
            print(f"  No bins with ≥2 replicates for {condition_dir}!")
        return pd.DataFrame(), {}

    # Step 4 — contamination
    contam = _estimate_contamination_clean(
        data_root, condition_dir, bin_edges, verbose=verbose,
    )
    df_agg["contam_frac"] = df_agg["bin_id"].map(lambda b: contam.get(b, 0.0))

    info = {
        "fsk_ceiling": fsk_ceiling,
        "reporter_bg_old": reporter_bg_old,
        "reporter_bg_new": reporter_bg_new,
        "bin_edges": bin_edges, "n_files": len(df_qc),
        "dates": dates, "df_qc": df_qc, "df_raw": df_raw,
        "contam_histogram": contam,
    }
    return df_agg, info
