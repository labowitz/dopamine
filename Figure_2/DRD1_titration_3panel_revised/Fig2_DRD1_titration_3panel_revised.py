#!/usr/bin/env python3
"""Figure 2 B/C/D - DRD1 titration, three panels.

Same data set as thesis Fig 2.4 / Fig2b: HALO-DRD1 baseline + siNT
files dated Feb 6–10, 2026 (pre-Feb 14 cutoff).

Panel layout (left → right):
  a. Receptor expression histogram (log₁₀ PE-A). Bars colored by PE-A
     bin (viridis); PBS untransfected control overlaid in pink.
  b. Cit/KO response vs dopamine — one line per PE-A bin.
  c. Cit/KO response vs PE-A — one line per dopamine dose (discrete
     YlOrBr colorbar).

Styling follows the project's `_shared/figure_style.py`:
  • Arial 7 pt throughout (via `apply_style()`).
  • Subtle Gαs (orange) background wash on every axes (BG_GS) to
    flag DRD1 as a Gαs-coupled receptor — same convention as Fig 2.4c.
  • Both PE-A axes shown in linear coordinates on log₁₀(PE-A) values
    so the histogram and the right panel share an axis convention.
  • Right-panel colorbar is discrete: one swatch per nonzero
    concentration on a high-contrast YlOrBr ramp.

"""
import os, sys, re, glob
from pathlib import Path
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.cm import ScalarMappable

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = None
for _p in [HERE, *HERE.parents]:
    if (_p / ".project_root").exists():
        PROJECT_ROOT = _p; break
if PROJECT_ROOT is None:
    raise RuntimeError("Could not find .project_root.")
sys.path.insert(0, str(PROJECT_ROOT / "_shared"))
sys.path.insert(0, str(PROJECT_ROOT / "_shared" / "src"))

from figure_style import (
    apply_style, cm_to_inch,
    COLOR_GS, COLOR_GI,
    FONT_SIZE, FONT_SIZE_TICK, FONT_SIZE_TITLE,
)
apply_style()
import qc_diagnostics as qc

# DRD1 (Gαs) background wash — same recipe Fig 2.4c uses
_alpha = 0.06
BG_GS = tuple(_alpha * c + (1 - _alpha) for c in mcolors.to_rgb(COLOR_GS))

# ── Paths and dates (OLD BATCH = thesis Fig 2.4 / Fig2b) ──────────────────────
DATA = PROJECT_ROOT / 'DataGated_npy'
if not DATA.is_dir():                      # deposit bundle does not carry the gated arrays
    _p = PROJECT_ROOT
    for _ in range(4):
        if (_p / 'DataGated_npy').is_dir(): DATA = _p / 'DataGated_npy'; break
        _p = _p.parent
print(f"DataGated_npy: {DATA}  exists={DATA.is_dir()}")
BASELINE_DIRS = [
    DATA / 'HALO-DRD1__dopamine__baseline',
    DATA / 'HALO-DRD1__dopamine__baseline-siNT',
]
PBS_DIR = DATA / 'control__PBS'

# Untransfected-control overlay
# ------------------------------
# Every untransfected well available at each dose, as a within-batch,
# within-plate seven-dose series (Exp_20261119 rows E and F) pooled with the
# single-dose control wells from 11-13 Oct 2026.
#
# Replicate note: at 100 uM one 19 Nov well (rep2) reads 6.22 against 3.91 for
# its sister. Seven earlier wells across four days read 3.57 to 4.28, the same
# range as vehicle. Its rise is uniform across the whole PE axis, including
# cells below PE 200 that carry no label (3.98 -> 6.09), whereas a
# contaminating transfected population would lift the high-PE bins only. It is
# retained in the mean rather than dropped.

R24 = PROJECT_ROOT / 'SI_Figures' / 'S03_unlabeled_cells_antagonist' / 'data'

# Every untransfected well available at each dose, not only the 19 Nov series.
# Patterns are lists because the three sources use different filename schemes:
#   untx__<date>__rep<k>__vehicle | __dopamine_<M>   single-dose control wells
#   untxseries__20261007__<M>                        partial 4-dose series
#   untx__20261119__rep<k>__dopamine_<M>             the full 7-dose series
# Replicates per dose: 8, 2, 2, 3, 3, 3, 9.
UNTX_SOURCES = [
    (0.0,   'npz', [str(R24 / 'untx__20261119__rep*__dopamine_0.npz'),
                    str(R24 / 'untx__2026101*__rep*__vehicle.npz')]),
    (1e-9,  'npz', [str(R24 / 'untx__20261119__rep*__dopamine_1e-9.npz')]),
    (1e-8,  'npz', [str(R24 / 'untx__20261119__rep*__dopamine_1e-8.npz')]),
    (1e-7,  'npz', [str(R24 / 'untx__20261119__rep*__dopamine_1e-7.npz'),
                    str(R24 / 'untxseries__*__1e-07.npz')]),
    (1e-6,  'npz', [str(R24 / 'untx__20261119__rep*__dopamine_1e-6.npz'),
                    str(R24 / 'untxseries__*__1e-06.npz')]),
    (1e-5,  'npz', [str(R24 / 'untx__20261119__rep*__dopamine_1e-5.npz'),
                    str(R24 / 'untxseries__*__1e-05.npz')]),
    (1e-4,  'npz', [str(R24 / 'untx__20261119__rep*__dopamine_1e-4.npz'),
                    str(R24 / 'untx__2026101*__rep*__dopamine_1e-4.npz'),
                    str(R24 / 'untxseries__*__0.0001.npz')]),
]
UNTX_COLOR = 'deeppink'          # matches the panel (a) untransfected outline

OLD_BATCH_DATES = ['20260206', '20260207', '20260209', '20260210']

PEA_THRESH = 1.0
N_BINS = 60      # bumped from 30 — plenty of cells per bin for finer resolution
MIN_CELLS_PER_BIN = 25

# x-axis cap for the histogram and right panel (user-requested)
HIST_LOG_PE_MIN = 0.0
HIST_LOG_PE_MAX = 6.0

# ── Helpers ───────────────────────────────────────────────────────────────────
def file_date(fp):
    m = re.search(r'(\d{8})\.npy$', fp);  return m.group(1) if m else None
def parse_conc(fp):
    m = re.search(r'dopamine[_]?(0|[0-9]*\.?[0-9]+(?:e[-+]?\d+)?)', os.path.basename(fp))
    return float(m.group(1)) if m else 0.0
def is_old_batch(fp):
    return file_date(fp) in OLD_BATCH_DATES

# ── Collect baseline files ────────────────────────────────────────────────────
all_files = []
for d in BASELINE_DIRS:
    all_files += sorted(glob.glob(str(d / '*.npy')))
old_files = [fp for fp in all_files if is_old_batch(fp)]
print(f"Baseline files (OLD batch): {len(old_files)}")

file_groups = defaultdict(list)
for fp in old_files:
    file_groups[parse_conc(fp)].append(fp)
concs = sorted(file_groups.keys())
print(f"Concentrations: {concs}")

# ── Pool PE-A across all baseline files to define bin edges ───────────────────
all_pe, all_ratio_per_file = [], []
for fp in old_files:
    try: d = qc.load_and_gate(fp)
    except Exception: continue
    pe, rt = d['channels']['PE-A'], d['ratio']
    mask = pe > PEA_THRESH
    if mask.sum() == 0: continue
    all_pe.append(pe[mask])
    all_ratio_per_file.append((fp, pe[mask], rt[mask]))

pooled_pe = np.concatenate(all_pe)
log_pe_lo, log_pe_hi = np.percentile(np.log10(pooled_pe), [1.0, 99.0])
bin_edges  = np.logspace(log_pe_lo, log_pe_hi, N_BINS + 1)
bin_centers = 10 ** (0.5 * (np.log10(bin_edges[:-1]) + np.log10(bin_edges[1:])))
log_bin_centers = np.log10(bin_centers)
print(f"PE-A bin range (log10): [{log_pe_lo:.2f}, {log_pe_hi:.2f}], {N_BINS} bins")

# ── Per-(conc, bin) median Cit/KO, averaged across files ──────────────────────
def bin_index(values, edges):
    idx = np.digitize(values, edges) - 1
    return np.clip(idx, 0, len(edges) - 2)

per_file_medians = defaultdict(list)
for fp, pea_g, ratio_g in all_ratio_per_file:
    c = parse_conc(fp)
    bi = bin_index(pea_g, bin_edges)
    for b in range(N_BINS):
        sel = (bi == b)
        if sel.sum() < MIN_CELLS_PER_BIN: continue
        per_file_medians[(c, b)].append(float(np.median(ratio_g[sel])))

resp = np.full((N_BINS, len(concs)), np.nan)
for ci, c in enumerate(concs):
    for b in range(N_BINS):
        vals = per_file_medians.get((c, b), [])
        if vals: resp[b, ci] = np.mean(vals)

# Normalize to the maximum across the full response matrix so the
# middle and right panels share a 0–1 scale.
resp_max = np.nanmax(resp)
resp = resp / resp_max
print(f"Normalization: Cit/KO max = {resp_max:.3f} → response rescaled to [0, 1]")

# ── PBS control distribution for the histogram (pink overlay) ─────────────────
pbs_pe = []
for fp in sorted(glob.glob(str(PBS_DIR / '*.npy'))):
    try: d = qc.load_and_gate(fp)
    except Exception: continue
    pe = d['channels']['PE-A']
    mask = pe > PEA_THRESH
    if mask.sum(): pbs_pe.append(pe[mask])
pbs_pe = np.concatenate(pbs_pe) if pbs_pe else np.array([])
print(f"PBS control cells: {pbs_pe.size}")

# ── Plot ──────────────────────────────────────────────────────────────────────
WIDTH_CM  = 17.4
HEIGHT_CM = 6.5
fig, axes = plt.subplots(
    1, 3,
    figsize=(cm_to_inch(WIDTH_CM), cm_to_inch(HEIGHT_CM)),
    gridspec_kw=dict(width_ratios=[0.95, 1.0, 1.0]),
    constrained_layout=True,
)
ax_H, ax_DR, ax_PE = axes
for a in axes:
    a.set_facecolor(BG_GS)

cmap_bins = plt.get_cmap('viridis')
real_concs = np.array([c for c in concs if c > 0])
zero_pos   = real_concs.min() / 10.0 if real_concs.size else 1e-10

# ── (a) Histogram of HALO-DRD1 surface expression ──
# Span the FULL data range, not just the analysis (1st-99th percentile)
# slice. Each bar is coloured by where it sits on the analysis-bin
# viridis ramp; bars outside the analysis range fall to the extreme
# colors at either end.
log_pe = np.log10(pooled_pe)
N_HIST = 80
data_lo = max(HIST_LOG_PE_MIN, np.floor(log_pe.min()))
data_hi = min(HIST_LOG_PE_MAX, np.ceil(log_pe.max()))
hist_edges_full = np.linspace(data_lo, data_hi, N_HIST + 1)
hist_counts, _  = np.histogram(log_pe, bins=hist_edges_full)
widths = np.diff(hist_edges_full)
analysis_lo, analysis_hi = log_pe_lo, log_pe_hi
for b in range(N_HIST):
    centre = 0.5 * (hist_edges_full[b] + hist_edges_full[b + 1])
    # Map this bar's center to the analysis-bin viridis ramp.
    t = (centre - analysis_lo) / max(analysis_hi - analysis_lo, 1e-9)
    t = float(np.clip(t, 0.0, 1.0))
    ax_H.bar(hist_edges_full[b], hist_counts[b], width=widths[b],
             align='edge', color=cmap_bins(t), edgecolor='none')
if pbs_pe.size:
    log_pbs = np.log10(pbs_pe)
    overlay_edges = np.linspace(data_lo, data_hi, N_HIST + 1)
    pbs_counts, _ = np.histogram(log_pbs, bins=overlay_edges)
    scale = (0.6 * hist_counts.max()) / max(pbs_counts.max(), 1)
    ax_H.step(overlay_edges[:-1], pbs_counts * scale, where='post',
              color='deeppink', lw=0.6,
              label='Untransfected')
ax_H.set_xlim(HIST_LOG_PE_MIN, HIST_LOG_PE_MAX)
ax_H.set_xlabel('HALO-DRD1 surface (log$_{10}$ PE-A)')
ax_H.set_ylabel('Cell count')
ax_H.set_title('Receptor expression', fontsize=FONT_SIZE_TITLE)
if pbs_pe.size:
    ax_H.legend(loc='upper right', frameon=False, fontsize=FONT_SIZE_TICK - 1)

# ── (b) Response vs [DA], one line per PE-A bin ──
for b in range(N_BINS):
    color = cmap_bins(b / (N_BINS - 1))
    y_b = resp[b, :]
    if np.isfinite(y_b).sum() < 2: continue
    x = np.where(np.array(concs) > 0, np.array(concs), zero_pos)
    ax_DR.plot(x, y_b, '-o', color=color, lw=0.5, ms=2,
               markeredgecolor='none', alpha=0.9)

untx_x, untx_y, untx_n = [], [], []
for _dose, _kind, _pat in UNTX_SOURCES:
    _vals = []
    _files = []
    for _p in ([_pat] if isinstance(_pat, str) else _pat):
        _files.extend(sorted(glob.glob(_p)))
    for _fp in sorted(set(_files)):
        try:
            if _kind == 'npy':
                _d = qc.load_and_gate(_fp); _r = _d['ratio']
            else:
                _r = np.load(_fp, allow_pickle=True)['ratio']
        except Exception:
            continue
        if len(_r): _vals.append(float(np.median(_r)))
    if _vals:
        untx_x.append(_dose if _dose > 0 else zero_pos)
        untx_y.append(float(np.mean(_vals)) / resp_max)
        untx_n.append(len(_vals))
if untx_x:
    print(f"Untransfected overlay: {list(zip(untx_x, [round(v,4) for v in untx_y], untx_n))}")
    _style = '--' if len(untx_x) < len(concs) else '-'
    ax_DR.plot(untx_x, untx_y, _style, color=UNTX_COLOR, lw=1.0, zorder=10)
    ax_DR.plot(untx_x, untx_y, 'o', color=UNTX_COLOR, ms=3.0,
               markeredgecolor='white', markeredgewidth=0.4, zorder=11)
    # label inline, in the clear band between the overlay and the dimmest bins
    ax_DR.annotate('Untransfected', xy=(untx_x[0], untx_y[0]),
                   xytext=(2.0, 3.5), textcoords='offset points',
                   color=UNTX_COLOR, fontsize=FONT_SIZE_TICK - 1,
                   ha='left', va='bottom', zorder=12)

ax_DR.set_xscale('log')
ax_DR.set_xlabel('Dopamine [M]')
ax_DR.set_ylabel('Normalized cAMP response')
ax_DR.set_title('Dose-response (per expression bin)',
                fontsize=FONT_SIZE_TITLE)
xt = [zero_pos] + list(real_concs)
xt_labels = ['0'] + [f'$10^{{{int(np.log10(c))}}}$' for c in real_concs]
ax_DR.set_xticks(xt); ax_DR.set_xticklabels(xt_labels)

# ── (c) Response vs PE-A on log₁₀ PE-A axis, one line per [DA] dose ──
# Use a purple ramp on the right panel — high contrast against the
# Gαs-orange background wash (BG_GS), and avoids semantic clash with
# the DRD2 (Gαi) blue convention used elsewhere in the project.
cmap_doses_cont = plt.get_cmap('Purples')
n_doses_all = len(concs)             # 7 doses, including 0
# Categorical Purples ramp covering ALL doses, including 0 as the
# palest violet swatch (no gray).
dose_color_positions = np.linspace(0.25, 1.0, n_doses_all)
dose_colors_list = [cmap_doses_cont(p) for p in dose_color_positions]
dose_color = {c: dose_colors_list[i] for i, c in enumerate(concs)}

# Track which bin centers actually have data for ANY dose so we can
# tighten the x-axis to the populated range.
any_finite = np.zeros(N_BINS, dtype=bool)
for ci, c in enumerate(concs):
    y_c = resp[:, ci]
    mask = np.isfinite(y_c)
    any_finite |= mask
    if mask.sum() < 2: continue
    ax_PE.plot(log_bin_centers[mask], y_c[mask], '-o', color=dose_color[c],
               lw=0.7, ms=2.2, markeredgecolor='none')
populated = log_bin_centers[any_finite]
if populated.size:
    pad = 0.5 * (log_bin_centers[1] - log_bin_centers[0])
    ax_PE.set_xlim(populated.min() - pad, populated.max() + pad)
ax_PE.set_xlabel('HALO-DRD1 surface (log$_{10}$ PE-A)')
ax_PE.set_ylabel('Normalized cAMP response')
ax_PE.set_title('Expression-response (per dopamine dose)',
                fontsize=FONT_SIZE_TITLE)

# Discrete colorbar — one swatch per dose (including 0 as the lightest).
# Categorical (non-log) encoding so 0 has its own swatch labelled "0".
discrete_cmap = mcolors.ListedColormap(dose_colors_list)
boundaries = np.arange(n_doses_all + 1) - 0.5
norm_disc = mcolors.BoundaryNorm(boundaries, ncolors=n_doses_all)
sm = ScalarMappable(norm=norm_disc, cmap=discrete_cmap); sm.set_array([])
cax = ax_PE.inset_axes([1.04, 0.05, 0.05, 0.90])
cb = fig.colorbar(sm, cax=cax, ticks=np.arange(n_doses_all))
cb.set_label('Dopamine [M]', fontsize=FONT_SIZE_TICK - 1)
def _dose_label(c):
    if c == 0: return '0'
    return f'$10^{{{int(np.log10(c))}}}$'
cb.ax.set_yticklabels([_dose_label(c) for c in concs],
                      fontsize=FONT_SIZE_TICK - 2)

# Match y-axis range across the two response panels. Lower bound sits
# just below the data minimum, upper bound just above 1 (the max).
y_min_data = float(np.nanmin(resp))
if untx_y: y_min_data = min(y_min_data, float(np.nanmin(untx_y)))
y_lo = np.floor((y_min_data - 0.01) * 20) / 20   # round down to nearest 0.05
for a in (ax_DR, ax_PE):
    a.set_ylim(y_lo, 1.05)
    ticks = np.arange(np.ceil(y_lo * 4) / 4, 1.01, 0.25)
    a.set_yticks(ticks)
print(f"Response min = {y_min_data:.3f} → y-axis lower = {y_lo:.2f}")

fig.suptitle('HALO-DRD1 — single-cell dopamine titration',
             fontsize=FONT_SIZE_TITLE)

outpath = HERE / 'Fig2_DRD1_titration_3panel_revised.png'
fig.savefig(outpath, dpi=300, bbox_inches='tight')
fig.savefig(outpath.with_suffix('.svg'), bbox_inches='tight')
plt.close()
print(f"\nSaved: {outpath}")
print(f"Saved: {outpath.with_suffix('.svg')}")
