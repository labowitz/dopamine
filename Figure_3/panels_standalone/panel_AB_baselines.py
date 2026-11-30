"""Fig 3 — Panel A (DRD1 baseline) + Panel B (DRD2 baseline +forskolin).

Verbatim copy of the Fig 2.4 panel A pipeline, restricted to DRD1 + DRD2.
Includes all QC steps: batch-specific reporter floors, contamination from
control__PBS / control__forskolin folders, fit_single_receptor with
fit_contam=True, per-date rescale (DA>0 anchored separately from DA=0
drift correction) for DRD2.

Output: Fig3_AB_baselines.{svg,png,pdf}
"""
import os
import re
import sys
import glob
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.cm import ScalarMappable
from pathlib import Path

# Project root + shared imports (same as Fig 2.4 panel A)
_cur = Path(__file__).resolve().parent
for _p in [_cur, *_cur.parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        sys.path.insert(0, str(_p / "_shared" / "src"))
        break

import paths as P            # noqa
import figure_style as fs    # noqa
import dopamine_model as dm  # noqa
import qc_diagnostics as qc  # noqa

DATA_ROOT = str(P.DATA_GATED_DIR)
fs.apply_style()
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42})

# =====================================================================
# Cell 4 equivalent — Receptor configs (restricted to DRD1 + DRD2)
# =====================================================================
CONDITION_DIRS = {
    "DRD1": "HALO-DRD1__dopamine__baseline",
    "DRD2": "HALO-DRD2__dopamine__forskolin",
}
DATES = {
    "DRD1": ["20260206", "20260207", "20260209", "20260210"],
    "DRD2": ["20260206", "20260208", "20260227", "20260302", "20260331"],
}
COUPLING_LABEL = {"DRD1": "Gs", "DRD2": "Gi"}
REC_ORDER = ["DRD1", "DRD2"]
GS_RECEPTORS = {"DRD1"}

# =====================================================================
# Cell 6 equivalent — Reporter floor measurement
# =====================================================================
FSK_CEILING = qc.FSK_CEILING
BATCH_CUTOFF = qc.BATCH_CUTOFF_DATE

def _measure_reporter_floor(pea_thresh=660, min_cells=50):
    signas_dir = os.path.join(DATA_ROOT, "HALO-DRD1__dopamine__siGNAS")
    bg_old, bg_new = [], []
    for fp in sorted(glob.glob(os.path.join(signas_dir, "*.npy"))):
        fname = os.path.basename(fp)
        if "siGNAS-2ul" not in fname or "_dopamine_0_" not in fname:
            continue
        dm_m = re.search(r'(\d{8})\.npy$', fname)
        if not dm_m:
            continue
        date_int = int(dm_m.group(1))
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
    return bg_old, bg_new

bg_old, bg_new = _measure_reporter_floor()
REPORTER_BG_OLD = float(np.mean(bg_old)) if bg_old else 1.0
REPORTER_BG_NEW = float(np.mean(bg_new)) if bg_new else 1.0

def reporter_bg_for_date(date_str):
    return REPORTER_BG_OLD if int(date_str) <= BATCH_CUTOFF else REPORTER_BG_NEW

# Contamination response (Gs PBS-control median)
_ctrl_path = os.path.join(DATA_ROOT, 'control__PBS')
_ctrl_ratios = []
for _fp in sorted(glob.glob(os.path.join(_ctrl_path, '*.npy'))):
    _d = qc.load_and_gate(_fp)
    _ctrl_ratios.append(np.median(_d['ratio']))
CONTAM_RESPONSE_GS = float(np.mean([(r - REPORTER_BG_OLD) / (FSK_CEILING - REPORTER_BG_OLD)
                                    for r in _ctrl_ratios]))
print(f"Reporter floors  old={REPORTER_BG_OLD:.4f}  new={REPORTER_BG_NEW:.4f}")
print(f"CONTAM_RESPONSE_GS = {CONTAM_RESPONSE_GS:.4f}")

# =====================================================================
# Cell 9 equivalent — extract_from_datagated (verbatim)
# =====================================================================
def _estimate_contamination_clean(condition_dir, bin_edges, verbose=True):
    is_forskolin = 'forskolin' in condition_dir
    ctrl_dir = 'control__forskolin' if is_forskolin else 'control__PBS'
    ctrl_path = os.path.join(DATA_ROOT, ctrl_dir)
    none_pea = []
    for fp in sorted(glob.glob(os.path.join(ctrl_path, '*.npy'))):
        data = qc.load_and_gate(fp)
        pea = data['channels']['PE-A']
        none_pea.append(pea[pea > 1.0])
    if not none_pea:
        return {}
    none_pool = np.concatenate(none_pea)
    rec_pea = []
    rec_path = os.path.join(DATA_ROOT, condition_dir)
    for fp in sorted(glob.glob(os.path.join(rec_path, '*.npy'))):
        data = qc.load_and_gate(fp)
        pea = data['channels']['PE-A']
        rec_pea.append(pea[pea > 1.0])
    if not rec_pea:
        return {}
    rec_pool = np.concatenate(rec_pea)
    none_counts = np.histogram(none_pool, bins=bin_edges)[0].astype(float)
    rec_counts = np.histogram(rec_pool, bins=bin_edges)[0].astype(float)
    none_frac = none_counts / none_counts.sum() if none_counts.sum() > 0 else none_counts
    rec_frac = rec_counts / rec_counts.sum() if rec_counts.sum() > 0 else rec_counts
    low_bins = [i for i in range(len(bin_edges) - 1)
                if np.sqrt(bin_edges[i] * bin_edges[i + 1]) < 100]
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

def extract_from_datagated(condition_dir, dates, n_bins=14, pe_a_thresh=120.0,
                            min_cells=200, apply_perdate_rescale=False,
                            verbose=False):
    dirpath = os.path.join(DATA_ROOT, condition_dir)
    bin_edges = qc.compute_absolute_bin_edges(
        DATA_ROOT, condition_dir, n_bins=n_bins, date_filter=dates, verbose=verbose,
    )
    raw_rows = []
    qc_summary = []
    for fp in sorted(glob.glob(os.path.join(dirpath, "*.npy"))):
        fname = os.path.basename(fp)
        dm_match = re.search(r'(\d{8})\.npy$', fname)
        date_str = dm_match.group(1) if dm_match else "unknown"
        if date_str not in dates:
            continue
        cm = re.search(r'(?:dopamine|quinpirole|skf|quindop)[_]?'
                       r'(0|[0-9]*\.?[0-9]+(?:e[-+]?\d+)?)',
                       fname, re.IGNORECASE)
        conc = float(cm.group(1)) if cm else 0.0
        try:
            data = qc.load_and_gate(fp)
        except Exception:
            continue
        qc_summary.append({'filename': fname, 'date': date_str, 'conc': conc,
                           'n_total': data['n_total'], 'n_gated': data['n_gated'],
                           'gate_frac': data['gate_frac']})
        bg = reporter_bg_for_date(date_str)
        denom = FSK_CEILING - bg
        for b in qc.bin_cells(data, bin_edges, min_cells=min_cells):
            if b['bin_center'] < pe_a_thresh:
                continue
            y_norm = (b['ratio_median'] - bg) / denom
            raw_rows.append({
                'date': date_str, 'conc': conc, 'bin_id': b['bin_id'],
                'bin_center': b['bin_center'], 'pea_median': b['pea_median'],
                'n_cells': b['n_cells'], 'ratio_median_raw': b['ratio_median'],
                'reporter_bg': bg, 'denom': denom, 'ratio_norm': y_norm,
            })
    df_raw = pd.DataFrame(raw_rows)
    df_qc = pd.DataFrame(qc_summary)

    # Per-date rescale (DRD2): separate DA>0 anchor from DA=0 drift correction
    if apply_perdate_rescale:
        anchor_bin = int(df_raw['bin_id'].min())
        anchors, drifts = {}, {}
        for date_str, dgrp in df_raw.groupby('date'):
            pos = dgrp[(dgrp['bin_id'] == anchor_bin) & (dgrp['conc'] > 0)]
            zer = dgrp[(dgrp['bin_id'] == anchor_bin) & (dgrp['conc'] == 0)]
            anchors[date_str] = float(np.nanmedian(pos['ratio_norm'])) if len(pos) else 1.0
            drifts[date_str] = float(np.nanmedian(zer['ratio_norm'])) if len(zer) else anchors[date_str]
        df_raw['anchor_d'] = df_raw['date'].map(anchors)
        df_raw['drift_d'] = df_raw['date'].map(drifts)
        scale = np.where(df_raw['conc'].values > 0,
                         df_raw['anchor_d'].values, df_raw['drift_d'].values)
        df_raw['ratio_norm'] = df_raw['ratio_norm'].values / scale

    # Aggregate
    grouped = df_raw.groupby(['conc', 'bin_id'])
    agg_rows = []
    rng = np.random.default_rng(42)
    for (conc, bid), grp in grouped:
        vals = grp['ratio_norm'].values
        n_reps = len(grp['date'].unique())
        if n_reps < 2:
            continue
        boot = np.array([rng.choice(vals, len(vals), replace=True).mean()
                         for _ in range(10_000)])
        agg_rows.append({
            'conc': conc, 'bin_id': int(bid),
            'response_mean': float(np.mean(vals)),
            'response_sem': float(np.std(vals) / np.sqrt(len(vals))),
            'n_reps': n_reps, 'expr_center': grp['bin_center'].iloc[0],
            'expr_median': grp['pea_median'].median(),
            'ci_lo': float(np.percentile(boot, 2.5)),
            'ci_hi': float(np.percentile(boot, 97.5)),
        })
    df_agg = pd.DataFrame(agg_rows)
    contam = _estimate_contamination_clean(condition_dir, bin_edges, verbose=verbose)
    df_agg['contam_frac'] = df_agg['bin_id'].map(lambda b: contam.get(b, 0.0))
    info = {'bin_edges': bin_edges, 'df_qc': df_qc, 'contam_histogram': contam}
    return df_agg, info

# =====================================================================
# Cell 11 equivalent — RECEPTORS configs (DRD1 + DRD2 only)
# =====================================================================
MODEL_KEYS = {"Kd", "n", "Km", "A", "y0", "Gpool", "rho0", "m"}
RECEPTORS = {
    "DRD1": dict(
        n_bins=14, pe_a_thresh=120.0, fix_kd=True, fit_m=True, coupling="Gs",
        truncate=True, vehicle_ceiling_frac=0.55,
        contam_response=CONTAM_RESPONSE_GS,
        param_spec={
            "Kd": (2.356e-6, 1e-10, 1e-3), "n": (1.0, 0.3, 4.0),
            "Km": (500.0, 1.0, 1e7), "A": (1.0, 0.01, 5.0),
            "y0": (0.0, -0.5, 0.5), "rho0": (0.01, 0.0, 0.5),
            "m": (1.5, 1.0, 5.0),
        },
    ),
    "DRD2": dict(
        n_bins=14, pe_a_thresh=120.0, fix_kd=True, fit_m=True, coupling="Gi",
        truncate=False, apply_perdate_rescale=True, contam_response=1.0,
        param_spec={
            "Kd": (2.57e-7, 1e-10, 1e-3), "n": (1.0, 0.3, 4.0),
            "Km": (500.0, 1.0, 1e7), "A": (-0.8, -5.0, -0.01),
            "y0": (1.0, 0.0, 2.0), "rho0": (0.01, 0.01, 0.5),
            "m": (1.5, 1.0, 5.0),
        },
    ),
}

# =====================================================================
# Cell 13 equivalent — Extract + fit each receptor
# =====================================================================
results = {}
for rec in REC_ORDER:
    cfg = RECEPTORS[rec]
    print(f"\n--- {rec} ({cfg['coupling']}) ---")
    df, info = extract_from_datagated(
        CONDITION_DIRS[rec], DATES[rec],
        n_bins=cfg['n_bins'], pe_a_thresh=cfg['pe_a_thresh'],
        apply_perdate_rescale=cfg.get('apply_perdate_rescale', False),
        verbose=False,
    )
    if df.empty:
        print(f"  No data for {rec}!")
        continue
    fit_kwargs = dict(
        receptor=rec, param_spec=cfg['param_spec'],
        fix_Kd=cfg['fix_kd'], fit_m=cfg['fit_m'],
        fit_contam=True, min_bin=0,
        contam_response=cfg['contam_response'],
        n_bootstrap=0, verbose=False,
    )
    res = dm.fit_single_receptor(df, **fit_kwargs)
    if cfg.get('truncate'):
        frac_cutoff = cfg['vehicle_ceiling_frac']
        veh = df[df['conc'] == 0].sort_values('bin_id')
        keep = []
        for _, row in veh.iterrows():
            bg = REPORTER_BG_OLD
            denom = FSK_CEILING - bg
            raw_ratio = row['response_mean'] * denom + bg
            if raw_ratio / FSK_CEILING < frac_cutoff:
                keep.append(int(row['bin_id']))
        df = df[df['bin_id'].isin(keep)].copy()
        res = dm.fit_single_receptor(df, **fit_kwargs)
    print(f"  {len(df['bin_id'].unique())} bins, R²={res['r_squared']:.4f}")
    results[rec] = dict(df=df, res=res, info=info, cfg=cfg)

# =====================================================================
# Cell 17 equivalent — Render figure (sized for Fig 3 placement)
# =====================================================================
all_pea = []
for rec in REC_ORDER:
    if rec in results:
        all_pea.extend(results[rec]['df']['expr_center'].unique())
pea_min_global, pea_max_global = min(all_pea), max(all_pea)
norm_color = mcolors.LogNorm(vmin=max(pea_min_global, 100), vmax=pea_max_global)
cmap = mpl.colormaps.get_cmap('viridis')

_alpha = 0.08
BG_GS = tuple(_alpha * c + (1 - _alpha) for c in mpl.colors.to_rgb(fs.COLOR_GS))
BG_GI = tuple(_alpha * c + (1 - _alpha) for c in mpl.colors.to_rgb(fs.COLOR_GI))

# Resized for Fig 3 row 1 left zone (~10 cm wide × 4 cm tall + colorbar)
W_CM, H_CM = 10.0, 4.0
fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.06], wspace=0.10,
                      left=0.10, right=0.88, bottom=0.28, top=0.85)
axes = [fig.add_subplot(gs[0, i]) for i in range(2)]
cbar_ax = fig.add_subplot(gs[0, 2])

for idx, rec in enumerate(REC_ORDER):
    ax = axes[idx]
    if rec not in results:
        ax.set_visible(False)
        continue
    r = results[rec]
    df = r['df']
    res = r['res']
    p = {k: v for k, v in res['params'].items() if k in MODEL_KEYS}
    bg_color = BG_GS if rec in GS_RECEPTORS else BG_GI
    ax.set_facecolor(bg_color)
    contam_fitted = res.get('contam_fitted', {})
    contam_bg = res.get('contam_response', r['cfg']['contam_response'])
    conc_vals = np.sort(df['conc'].unique())
    real_concs = conc_vals[conc_vals > 0]
    zero_pos = real_concs.min() / 10.0
    conc_fine = np.logspace(np.log10(real_concs.min()) - 0.5,
                            np.log10(real_concs.max()) + 0.3, 200)
    Gpool = p.get('Gpool', res.get('Gpool', 1.0))
    for bid in sorted(df['bin_id'].unique()):
        sub = df[df['bin_id'] == bid].sort_values('conc')
        center = sub['expr_center'].iloc[0]
        tau = sub['expr_median'].iloc[0]
        color = cmap(norm_color(center))
        if contam_fitted and bid in contam_fitted:
            f_contam = contam_fitted[bid]
        else:
            f_contam = sub['contam_frac'].iloc[0] if 'contam_frac' in sub.columns else 0.0
        x_data = np.where(sub['conc'].values > 0, sub['conc'].values, zero_pos)
        ax.errorbar(x_data, sub['response_mean'].values,
                    yerr=sub['response_sem'].values,
                    fmt='o', color=color, ms=2.0, capsize=1.0, lw=0.5,
                    alpha=0.85, zorder=5)
        y_curve = dm.operational_model(
            conc_fine, tau, Kd=p['Kd'], n=p['n'], Km=p['Km'],
            A=p['A'], y0=p['y0'], Gpool=Gpool,
            rho0=p.get('rho0', 0.0), m=p.get('m', 1.0),
        )
        y_curve = (1.0 - f_contam) * y_curve + f_contam * contam_bg
        y_zero = float(dm.operational_model(
            0.0, tau, Kd=p['Kd'], n=p['n'], Km=p['Km'],
            A=p['A'], y0=p['y0'], Gpool=Gpool,
            rho0=p.get('rho0', 0.0), m=p.get('m', 1.0),
        ))
        y_zero = (1.0 - f_contam) * y_zero + f_contam * contam_bg
        ax.plot(np.concatenate([[zero_pos], conc_fine]),
                np.concatenate([[y_zero], y_curve]),
                color=color, lw=fs.LINE_WIDTH, alpha=0.85, zorder=3)
    ax.set_xscale('log')
    ax.set_xticks([zero_pos] + list(real_concs))
    ax.set_xticklabels(['0'] + [str(int(np.floor(np.log10(c)))) for c in real_concs])
    ax.minorticks_off()
    ax.set_xlim(zero_pos * 0.5, real_concs.max() * 3.0)
    ax.set_ylim(0, 1.2)
    if idx == 0:
        ax.set_ylabel('Normalized cAMP')
    else:
        ax.set_yticklabels([])
    ax.set_xlabel('[DA] (log₁₀ M)')
    title_color = fs.COLOR_GS if rec in GS_RECEPTORS else fs.COLOR_GI
    ax.set_title(f'{rec} ({COUPLING_LABEL[rec]})', color=title_color,
                 fontweight='bold')

sm = ScalarMappable(cmap=cmap, norm=norm_color)
sm.set_array([])
cbar = fig.colorbar(sm, cax=cbar_ax)
cbar.set_label('Receptor expression (a.u.)', fontsize=fs.FONT_SIZE)
cbar_ax.tick_params(labelsize=fs.FONT_SIZE - 1)

out = os.path.join(os.path.dirname(__file__), 'Fig3_AB_baselines')
for ext in ('svg', 'png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
print(f'Saved: {out}.{{svg,png,pdf}}')
