"""Shared data extraction for Fig 3 panel renderers.

Extracts:
  - DRD1 baseline (siNT, n=4 dates, old batch)
  - DRD2 baseline (forskolin, n=5 dates, with per-date forskolin-anchor rescale)
  - DRD1 + siGNAS 33 nM (new batch)
  - DRD1 + siGNAS 1 nM (Apr 9 single-day)

All four datasets share the same operational-model pipeline.
Locked fit parameters come from existing JSONs.
"""
import os
import re
import sys
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

# Resolve project root via .project_root sentinel
_cur = Path(__file__).resolve().parent
for _p in [_cur, *_cur.parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        sys.path.insert(0, str(_p / "_shared" / "src"))
        break

import paths as P                # noqa
import figure_style as fs        # noqa
import dopamine_model as dm      # noqa
import qc_diagnostics as qc      # noqa

PROJECT_ROOT = P.PROJECT_ROOT
DATA_ROOT = str(P.DATA_GATED_DIR)

FSK_CEILING = qc.FSK_CEILING            # 20.74
BATCH_CUTOFF = qc.BATCH_CUTOFF_DATE     # 20260214

# ─── Reporter floor measurement (one-shot at module load) ─────────────
def _measure_reporter_floor(pea_thresh=660, min_cells=50):
    signas_dir = os.path.join(DATA_ROOT, "HALO-DRD1__dopamine__siGNAS")
    bg_old, bg_new = [], []
    for fp in sorted(glob.glob(os.path.join(signas_dir, "*.npy"))):
        fname = os.path.basename(fp)
        if "siGNAS-2ul" not in fname or "_dopamine_0_" not in fname:
            continue
        m = re.search(r'(\d{8})\.npy$', fname)
        if not m:
            continue
        date_int = int(m.group(1))
        try:
            data = qc.load_and_gate(fp)
        except Exception:
            continue
        pea = data['channels']['PE-A']
        ratio = data['ratio']
        low_mask = pea < pea_thresh
        if low_mask.sum() >= min_cells:
            bg_val = float(np.median(ratio[low_mask]))
            (bg_old if date_int <= BATCH_CUTOFF else bg_new).append(bg_val)
    bg_old = float(np.median(bg_old)) if bg_old else 1.0343
    bg_new = float(np.median(bg_new)) if bg_new else 0.9685
    return bg_old, bg_new

REPORTER_BG_OLD, REPORTER_BG_NEW = _measure_reporter_floor()

def _reporter_bg_for_date(date_str):
    return REPORTER_BG_OLD if int(date_str) <= BATCH_CUTOFF else REPORTER_BG_NEW

def _bin_edges_for_pool(folders_dates, n_bins=14, condition_filter=None):
    pea_pool = []
    for cdir, dates in folders_dates:
        full = os.path.join(DATA_ROOT, cdir)
        for fp in sorted(glob.glob(os.path.join(full, "*.npy"))):
            fname = os.path.basename(fp)
            m = re.search(r'(\d{8})\.npy$', fname)
            if not m or m.group(1) not in dates:
                continue
            if condition_filter and condition_filter not in fname:
                continue
            try:
                data = qc.load_and_gate(fp)
                pea_pool.append(data['channels']['PE-A'])
            except Exception:
                continue
    pea_pool = np.concatenate(pea_pool)
    lo, hi = np.percentile(pea_pool, 2.0), np.percentile(pea_pool, 95.0)
    return np.logspace(np.log10(max(lo, 1.0)), np.log10(hi), n_bins + 1)

def extract_baseline(condition_dir, dates, n_bins=14, pe_a_thresh=120.0,
                     apply_perdate_rescale=False):
    """Single-receptor baseline extraction (Fig 2.4 panel A subset)."""
    bin_edges = _bin_edges_for_pool([(condition_dir, dates)], n_bins=n_bins)
    full_dir = os.path.join(DATA_ROOT, condition_dir)
    raw = []
    for fp in sorted(glob.glob(os.path.join(full_dir, "*.npy"))):
        fname = os.path.basename(fp)
        m = re.search(r'(\d{8})\.npy$', fname)
        if not m or m.group(1) not in dates:
            continue
        date_str = m.group(1)
        reporter_bg = _reporter_bg_for_date(date_str)
        denom = FSK_CEILING - reporter_bg
        cm = re.search(r'(?:dopamine|quinpirole)[_]?(0|[0-9]*\.?[0-9]+(?:e[-+]?\d+)?)',
                       fname, re.IGNORECASE)
        conc = float(cm.group(1)) if cm else 0.0
        try:
            data = qc.load_and_gate(fp)
        except Exception:
            continue
        for b in qc.bin_cells(data, bin_edges, min_cells=100):
            if b['bin_center'] < pe_a_thresh:
                continue
            raw.append(dict(
                date=date_str, conc=conc, bin_id=b['bin_id'],
                bin_center=b['bin_center'], pea_median=b['pea_median'],
                n_cells=b['n_cells'],
                ratio_norm=(b['ratio_median'] - reporter_bg) / denom,
            ))
    df_raw = pd.DataFrame(raw)
    if df_raw.empty:
        return df_raw
    if apply_perdate_rescale:
        for date in df_raw['date'].unique():
            mask_pos = (df_raw['date'] == date) & (df_raw['conc'] > 0)
            anchor = df_raw[mask_pos].sort_values('bin_id').head(1)
            if not anchor.empty:
                scale = 1.0 / anchor['ratio_norm'].iloc[0]
                df_raw.loc[mask_pos, 'ratio_norm'] *= scale
    agg = []
    for (conc, bid), grp in df_raw.groupby(['conc', 'bin_id']):
        vals = grp['ratio_norm'].values
        agg.append(dict(
            conc=conc, bin_id=int(bid),
            response_mean=float(np.mean(vals)),
            response_sem=float(np.std(vals) / np.sqrt(len(vals))) if len(vals) > 1 else 0.01,
            n_reps=len(vals),
            expr_center=grp['bin_center'].iloc[0],
            expr_median=grp['pea_median'].median(),
        ))
    return pd.DataFrame(agg)

# ─── Perturbation extractor (Fig 2.4 panel B/C — new batch) ───────────
def extract_perturbation(n_bins=14, pe_a_thresh=120.0,
                         vehicle_ceiling_frac=0.55):
    """Extract DRD1 WT (siNT) + siGNAS 33 nM + siGNAS 1 nM, all on shared bins."""
    BASE_DIRS = [
        ("HALO-DRD1__dopamine__baseline",     ["20260227", "20260305"]),
        ("HALO-DRD1__dopamine__baseline-siNT",
         ["20260324", "20260327", "20260402", "20260409"]),
    ]
    SIGNAS_DIR = "HALO-DRD1__dopamine__siGNAS"
    SIGNAS_2UL_DATES = ["20260227", "20260324", "20260327", "20260402", "20260409"]
    SIG_TITR_DIR = "HALO-DRD1__dopamine__siGNAS-titration"
    SIGNAS_005UL_DATES = ["20260409"]

    bin_edges = _bin_edges_for_pool(BASE_DIRS, n_bins=n_bins, condition_filter='siNT')

    def _extract(folders_dates, condition_filter=None):
        raw = []
        for cdir, dates in folders_dates:
            full = os.path.join(DATA_ROOT, cdir)
            for fp in sorted(glob.glob(os.path.join(full, '*.npy'))):
                fname = os.path.basename(fp)
                m = re.search(r'(\d{8})\.npy$', fname)
                if not m or m.group(1) not in dates:
                    continue
                if condition_filter and condition_filter not in fname:
                    continue
                date_str = m.group(1)
                reporter_bg = _reporter_bg_for_date(date_str)
                denom = FSK_CEILING - reporter_bg
                cm = re.search(r'dopamine[_]?(0|[0-9]*\.?[0-9]+(?:e[-+]?\d+)?)',
                               fname, re.IGNORECASE)
                conc = float(cm.group(1)) if cm else 0.0
                try:
                    data = qc.load_and_gate(fp)
                except Exception:
                    continue
                for b in qc.bin_cells(data, bin_edges, min_cells=100):
                    if b['bin_center'] < pe_a_thresh:
                        continue
                    raw.append(dict(
                        date=date_str, conc=conc, bin_id=b['bin_id'],
                        bin_center=b['bin_center'], pea_median=b['pea_median'],
                        n_cells=b['n_cells'],
                        ratio_norm=(b['ratio_median'] - reporter_bg) / denom,
                    ))
        df_raw = pd.DataFrame(raw)
        if df_raw.empty:
            return df_raw
        agg = []
        for (conc, bid), grp in df_raw.groupby(['conc', 'bin_id']):
            vals = grp['ratio_norm'].values
            agg.append(dict(
                conc=conc, bin_id=int(bid),
                response_mean=float(np.mean(vals)),
                response_sem=float(np.std(vals) / np.sqrt(len(vals))) if len(vals) > 1 else 0.01,
                n_reps=len(vals),
                expr_center=grp['bin_center'].iloc[0],
                expr_median=grp['pea_median'].median(),
            ))
        return pd.DataFrame(agg)

    df = _extract(BASE_DIRS, condition_filter='siNT')
    # WT truncation
    veh, keep = df[df['conc'] == 0].sort_values('bin_id'), []
    DENOM = FSK_CEILING - REPORTER_BG_NEW
    for _, row in veh.iterrows():
        raw_ratio = row['response_mean'] * DENOM + REPORTER_BG_NEW
        if raw_ratio / FSK_CEILING < vehicle_ceiling_frac:
            keep.append(int(row['bin_id']))
    df = df[df['bin_id'].isin(keep)].copy()
    keep_bins = sorted(df['bin_id'].unique())

    df_si = _extract([(SIGNAS_DIR, SIGNAS_2UL_DATES)], condition_filter='siGNAS-2ul')
    df_si = df_si[df_si['bin_id'].isin(keep_bins)].copy()

    df_005 = _extract([(SIG_TITR_DIR, SIGNAS_005UL_DATES)],
                      condition_filter='siGNAS-0.05ul')
    df_005 = df_005[df_005['bin_id'].isin(keep_bins)].copy()
    return df, df_si, df_005, keep_bins

# ─── Load locked params ───────────────────────────────────────────────
_HERE = Path(__file__).resolve().parent
BASELINE_PARAMS_PATH = (_HERE.parent / 'panel_B_DRD1_DRD2_baselines' /
                        'params' / 'Fig3B_all_receptors_source_params.json')
SIGNAS_PARAMS_PATH = (_HERE.parent / 'panel_D_DRD1_siGNAS_curves' /
                      'params' / 'Fig3D_DRD1_siGNAS_params.json')

def load_baseline_params():
    with open(BASELINE_PARAMS_PATH) as fh:
        d = json.load(fh)
    drd1 = {k: v['value'] for k, v in d['DRD1']['params'].items()}
    drd2 = {k: v['value'] for k, v in d['DRD2']['params'].items()}
    return drd1, drd2

def load_signas_params():
    """Returns: base (WT) params, plus 33 nM and 1 nM (G_fit, A_eff, Km_eff)."""
    with open(SIGNAS_PARAMS_PATH) as fh:
        d = json.load(fh)
    base = {k: v['value'] for k, v in d['baseline']['params'].items()}
    k33 = 'siGNAS_2ul'
    k1nM = 'siGNAS_0.05ul'
    return base, d[k33], d[k1nM]

# ─── Drop-only DRD1 perturbation extractor — minimal (uses Fig 2.4 logic) ──
extract_drd1_baseline = lambda: extract_baseline(
    "HALO-DRD1__dopamine__baseline",
    ["20260206", "20260207", "20260209", "20260210"], apply_perdate_rescale=False)
extract_drd2_baseline = lambda: extract_baseline(
    "HALO-DRD2__dopamine__forskolin",
    ["20260206", "20260208", "20260227", "20260302", "20260331"],
    apply_perdate_rescale=True)
