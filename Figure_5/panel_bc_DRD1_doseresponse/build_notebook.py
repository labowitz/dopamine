#!/usr/bin/env python3
"""Build panel_BC.ipynb — annotated notebook for thesis Fig 2.6 panels b & c.

Run once to generate the notebook. After building, the .ipynb is the
deliverable; this script can be deleted or kept as the source of truth.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
NB = HERE / 'panel_BC.ipynb'

def _split_lines(text):
    """Split text into a list of lines preserving trailing newlines (Jupyter convention)."""
    lines = text.split('\n')
    return [ln + '\n' for ln in lines[:-1]] + [lines[-1]]

def md(text):
    return {
        'cell_type': 'markdown',
        'metadata': {},
        'source': _split_lines(text),
    }

def code(text, outputs=None):
    return {
        'cell_type': 'code',
        'execution_count': None,
        'metadata': {},
        'source': _split_lines(text),
        'outputs': outputs or [],
    }

cells = [
    md("""# Thesis Figure 2.6 — Panels b & c

**DRD1 + siRNA-mediated AC perturbation: per-AC isolation fits and double-KD predictions.**

This notebook reproduces the figure end-to-end from the cached processed data
in `data/`. No raw flow cytometry files are required.

## What it does

1. Loads cached per-PE-A-bin medians + SEM (averaged across replicate plates).
2. Loads Phase D6 fitted parameters (per-AC enzymatic params + γ + K_sens).
3. Loads independently-calibrated cAMPing1 sensor parameters (y_max, n_sens).
4. Renders the two-row figure:
   - **Row b (FIT)**: 5 panels — WT, AC6 only, AC7 only, AC9 only, None (Triple).
   - **Row c (PREDICT)**: 3 panels — AC6+AC7, AC6+AC9, AC7+AC9 (cold predictions).

## Architecture summary (Phase D6)

ρ(DA) → D_Gs = τ·ρ → per-AC Hill (cAMP_i with V_max,i, Km,i, m_i, b_i) → sum across ACs → cAMPing1 sensor Hill (y_max, n_sens locked).

15 free parameters: 12 per-AC + b_0 (non-AC floor) + γ (qPCR→protein exponent) + K_sens (sensor calibration to D_total units)."""),
    md("""## 1. Imports and paths"""),
    code("""import json
from pathlib import Path
import sys

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.ticker as mticker
from matplotlib.cm import ScalarMappable

# Project paths
HERE = Path.cwd()                                # this notebook lives in panel_BC_DRD1_doseresponse/
DATA = HERE / 'data'
SRC  = HERE / 'src'
sys.path.insert(0, str(SRC))

# Local modules (minimal predict-only snapshot)
import figure_style as fs
import d6_predict as D6   # predict_drd1_d6, fractions_qpcr, sensor locks

print('Modules loaded')
print(f'  Sensor locks: y_max={D6.Y_MAX_LOCKED}, n_sens={D6.N_SENS_LOCKED}')"""),

    md("""## 2. Load cached processed data

`data/panel_4b_drd1.npz` contains per-condition arrays:
- `medians[ci, j]`: per-(dose, PE-A bin) mean across replicate plates.
- `sems[ci, j]`: SEM across plates (NaN if only 1 plate).
- `mask[ci, j]`: True if bin passes contamination filter and has ≥1 valid replicate.
- `pea_centres`, `conc`: bin centres and DA concentrations.

`data/panel_4b_meta.json` has the normalization parameters from the Fig 3 v3 pipeline."""),
    code("""cache = np.load(DATA / 'panel_4b_drd1.npz', allow_pickle=False)
with open(DATA / 'panel_4b_meta.json') as f:
    meta = json.load(f)
f_contam_drd1 = np.asarray(meta['f_contam_drd1'])

print('REPORTER_BG:', meta['REPORTER_BG'])
print('DENOM      :', meta['DENOM'])
print('PE-A bins  :', [round(x, 0) for x in meta['pea_centres_drd1']])
print('f_contam   :', [round(x, 3) for x in meta['f_contam_drd1']])

print('\\nConditions in cache:')
for cond in meta['CONDITIONS_DRD1']:
    print(f'  {cond}')"""),

    md("""## 3. Load Phase D6 fitted parameters

Architecture: 5 conditions FIT (WT + 3 isolations + Triple), 3 doubles PREDICTED cold."""),
    code("""with open(DATA / 'phase_d6_results.json') as f:
    d6_res = json.load(f)
P_d6 = d6_res['params']
contam_response = d6_res['CONTAM_RESPONSE']

# Fig 2c-locked Gs sub-pathway parameters
with open(DATA / 'Fig2c_DRD1_params.json') as f:
    fig2c = json.load(f)
def _v(p): return float(p['value']) if isinstance(p, dict) else float(p)
p_gs = {k: _v(v) for k, v in fig2c['baseline']['params'].items() if not k.startswith('cf_')}

print('Fig 2c-locked Gs sub-pathway:')
for k, v in p_gs.items():
    print(f'  {k:<6s} = {v}')

print('\\nPhase D6 fitted parameters:')
for k, v in P_d6.items():
    if not k.startswith('eps'):
        print(f'  {k:<8s} = {v:.4f}')

print('\\nPer-condition R²:')
for cond, m in d6_res['isolation_metrics'].items():
    print(f'  [FIT]     {cond:<28s}  R²={m[\"r2\"]:6.3f}  RMS={m[\"rms\"]:.3f}')
for cond, m in d6_res['predict_metrics'].items():
    print(f'  [PREDICT] {cond:<28s}  R²={m[\"r2\"]:6.3f}  RMS={m[\"rms\"]:.3f}')"""),

    md("""## 4. Load cAMPing1 sensor calibration

Independent FSK titration (28 wells across 2 dates × 2 replicates × 7 doses).
Joint Hill fit yields the sensor's intrinsic Hill: **y_max ≈ 0.92, n_sens ≈ 1.85**.
These are locked in D6 (only K_sens stays free, since it depends on the model's abstract D_total scale)."""),
    code("""with open(DATA / 'sensor_camping1_FSK.json') as f:
    sensor = json.load(f)

print('cAMPing1 sensor params (FSK calibration):')
for k, v in sensor.items():
    if isinstance(v, (int, float)):
        print(f'  {k:<20s} = {v}')
    elif isinstance(v, str) and len(v) < 100:
        print(f'  {k:<20s} = {v}')"""),

    md("""## 5. Helper functions for plotting"""),
    code("""# Row b — FIT panels (5)
ROW_B = [
    ('WT (siNT)',             'WT',           'no siRNA'),
    ('AC6 only (siAC7+9)',    'AC6 only',     'ΔAC7 + ΔAC9'),
    ('AC7 only (siAC6+9)',    'AC7 only',     'ΔAC6 + ΔAC9'),
    ('AC9 only (siAC6+7)',    'AC9 only',     'ΔAC6 + ΔAC7'),
    ('Triple KD (siAC6+7+9)', 'None',         'ΔAC6 + AC7 + AC9'),
]

# Row c — PREDICT panels (3 doubles)
ROW_C = [
    ('AC6+AC7 (siAC9)',       'AC6+AC7',      'ΔAC9'),
    ('AC6+AC9 (siAC7)',       'AC6+AC9',      'ΔAC7'),
    ('AC7+AC9 (siAC6)',       'AC7+AC9',      'ΔAC6'),
]

def get_drd1(cond):
    return {
        'medians':     cache[f'{cond}__medians'],
        'sems':        cache[f'{cond}__sems'],
        'mask':        cache[f'{cond}__mask'],
        'pea_centres': cache[f'{cond}__pea_centres'],
        'conc':        cache[f'{cond}__conc'],
    }

def fmt_dose(ax, conc):
    \"\"\"Log-scale X-axis with 'zero' position for DA=0.\"\"\"
    real = np.array([c for c in conc if c > 0]); real.sort()
    z = real.min() / 10.0
    ax.set_xscale('log')
    ax.set_xticks([z] + real.tolist())
    ax.set_xticklabels(['0'] + [f'{int(np.floor(np.log10(c)))}' for c in real],
                       fontsize=fs.FONT_SIZE - 1)
    ax.minorticks_off()
    ax.set_xlim(z * 0.5, real.max() * 3)
    return z, real

def wt_baseline_at_top_bin():
    \"\"\"WT vehicle (DA=0) y-value at the highest valid PE-A bin.\"\"\"
    ext = get_drd1('WT (siNT)')
    med, msk, conc = ext['medians'], ext['mask'], ext['conc']
    z = list(conc).index(0.0)
    for j in range(med.shape[1] - 1, -1, -1):
        if msk[z, j] and np.isfinite(med[z, j]):
            return float(med[z, j]), float(ext['pea_centres'][j])
    return None, None

WT_BASELINE, WT_TOP_PEA = wt_baseline_at_top_bin()
print(f'WT baseline at top PE-A bin (~{WT_TOP_PEA:.0f}): y={WT_BASELINE:.3f}')"""),

    md("""## 6. The plotting function

For each condition:
- Background tinted Gs-orange (Fig 2b convention).
- Dashed gray reference line at WT vehicle baseline (top PE-A).
- For each PE-A bin (viridis colored): solid line = model curve (with contamination correction); dots with error bars = data ± SEM across plates.
- Top-left badge: 'fit'/'predict' tag in green/red with R²."""),
    code("""def plot_panel(ax, ext, cond_name, norm_color, cmap, title_main, title_sub,
               status, r2):
    medians = ext['medians']
    sems    = ext['sems']
    mask    = ext['mask']
    pea     = ext['pea_centres']
    conc    = ext['conc']
    n_pe = medians.shape[1]
    z, real = fmt_dose(ax, conc)

    bg = tuple(0.08 * c + 0.92 for c in mpl.colors.to_rgb(fs.COLOR_GS))
    ax.set_facecolor(bg)

    # WT vehicle reference
    if WT_BASELINE is not None:
        ax.axhline(WT_BASELINE, color='#666', lw=0.6, ls='--', alpha=0.85, zorder=2)

    # Per-AC F_i for this condition (qPCR retentions × γ)
    F6, F7, F9, _ = D6.fractions_qpcr(cond_name, P_d6.get('gamma', 1.0))

    # Smooth DA grid for model curve
    da_fine = np.logspace(np.log10(real.min()) - 0.5,
                          np.log10(real.max()) + 0.3, 120)

    for j in range(n_pe):
        col_mask = mask[:, j]
        if col_mask.sum() < 2:
            continue
        y = medians[:, j].copy()
        ye = sems[:, j].copy()
        y[~col_mask] = np.nan
        x = np.where(np.asarray(conc) > 0, np.asarray(conc, float), z)
        good = np.isfinite(y)
        if good.sum() < 2:
            continue
        color = cmap(norm_color(pea[j]))

        # Model curve at this PE-A bin (with contam correction)
        tau = float(pea[j])
        fc = float(f_contam_drd1[j])
        y_curve = np.array([(1 - fc) * D6.predict_drd1_d6(da, tau, F6, F7, F9, P_d6, p_gs)
                            + fc * contam_response for da in da_fine])
        y0 = D6.predict_drd1_d6(0.0, tau, F6, F7, F9, P_d6, p_gs)
        y_zero = (1 - fc) * y0 + fc * contam_response
        x_full = np.concatenate([[z], da_fine])
        y_full = np.concatenate([[y_zero], y_curve])
        ax.plot(x_full, y_full, '-', color=color, lw=fs.LINE_WIDTH,
                alpha=0.85, zorder=3)

        # Data points with SEM error bars
        ye_safe = np.where(np.isfinite(ye), ye, 0)
        ax.errorbar(x[good], y[good], yerr=ye_safe[good],
                    fmt='o', color=color, ms=2.0, mew=0,
                    capsize=0.8, lw=0.4, alpha=0.95, zorder=4)

    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title(f'{title_main}\\n({title_sub})',
                 color=fs.COLOR_GS, fontsize=fs.FONT_SIZE,
                 pad=2, linespacing=1.05)

    # FIT vs PREDICT badge
    if status == 'fit':
        tag, tag_color = 'fit', '#2c5e2e'
    else:
        tag, tag_color = 'predict', '#a83232'
    r2_str = f' R²={r2:.2f}' if r2 is not None else ''
    ax.text(0.04, 0.95, f'{tag}{r2_str}',
            transform=ax.transAxes, ha='left', va='top',
            fontsize=fs.FONT_SIZE - 1.5, color=tag_color,
            style='italic', fontweight='bold')

print('plot_panel() defined')"""),

    md("""## 7. Build the two-row figure"""),
    code("""fs.apply_style()

# PE-A normalization for viridis (shared across all 8 panels)
all_pea = []
for cond, _, _ in ROW_B + ROW_C:
    ext = get_drd1(cond)
    any_valid = ext['mask'].any(axis=0)
    all_pea.extend(ext['pea_centres'][any_valid])
pea_min = max(min(all_pea), 100)
pea_max = max(all_pea)
norm_color = mcolors.LogNorm(vmin=pea_min, vmax=pea_max)
cmap = mpl.colormaps.get_cmap('viridis')

iso_metrics  = d6_res['isolation_metrics']
pred_metrics = d6_res['predict_metrics']

plt.rcParams['figure.constrained_layout.use'] = False
W_CM, H_CM = 17.4, 13.0
fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))

LM, RM = 0.05, 0.95
n_b = len(ROW_B)
gs_b = fig.add_gridspec(
    nrows=1, ncols=n_b + 1,
    width_ratios=[1] * n_b + [0.06],
    wspace=0.18, left=LM, right=RM, top=0.84, bottom=0.61,
)
axes_b = [fig.add_subplot(gs_b[0, i]) for i in range(n_b)]
cbar_ax_b = fig.add_subplot(gs_b[0, n_b])

n_c = len(ROW_C)
gs_c = fig.add_gridspec(
    nrows=1, ncols=n_b + 1,
    width_ratios=[1] * n_b + [0.06],
    wspace=0.18, left=LM, right=RM, top=0.36, bottom=0.10,
)
# Center 3 predict panels at column positions 1, 2, 3 of 5
axes_c = [fig.add_subplot(gs_c[0, i + 1]) for i in range(n_c)]

# Plot row b
for (cond, title, sub), ax in zip(ROW_B, axes_b):
    ext = get_drd1(cond)
    r2 = iso_metrics.get(cond, {}).get('r2')
    plot_panel(ax, ext, cond, norm_color, cmap, title, sub,
               status='fit', r2=r2)
    ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)
axes_b[0].set_ylabel('Normalized cAMP', labelpad=2)
for ax in axes_b[1:]:
    ax.set_yticklabels([])

# Plot row c
for (cond, title, sub), ax in zip(ROW_C, axes_c):
    ext = get_drd1(cond)
    r2 = pred_metrics.get(cond, {}).get('r2')
    plot_panel(ax, ext, cond, norm_color, cmap, title, sub,
               status='predict', r2=r2)
    ax.set_xlabel('[DA] (log₁₀ M)', labelpad=1, fontsize=fs.FONT_SIZE - 0.5)
axes_c[0].set_ylabel('Normalized cAMP', labelpad=2)
for ax in axes_c[1:]:
    ax.set_yticklabels([])

# Shared colorbar (row b)
sm = ScalarMappable(cmap=cmap, norm=norm_color); sm.set_array([])
cbar = fig.colorbar(sm, cax=cbar_ax_b)
cbar.set_label('PE-A (DRD1)', fontsize=fs.FONT_SIZE - 0.5, labelpad=2)
used = [t for t in [700, 1500, 2500] if pea_min <= t <= pea_max]
if len(used) < 2:
    used = [int(round(pea_min)), int(round(pea_max))]
cbar.ax.yaxis.set_major_locator(mticker.FixedLocator(used))
cbar.ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f'{int(round(v))}'))
cbar.ax.minorticks_off()
cbar.ax.tick_params(labelsize=fs.FONT_SIZE - 1, length=2.0)

# Row labels
fig.text(0.005, 0.99, 'b', fontsize=fs.FONT_SIZE + 2, fontweight='bold', va='top')
fig.text((LM + RM) / 2.0, 0.99,
         'DRD1 · per-AC isolations + WT + Triple → fit',
         ha='center', va='top', fontsize=fs.FONT_SIZE, color=fs.COLOR_GS)
fig.text(0.005, 0.46, 'c', fontsize=fs.FONT_SIZE + 2, fontweight='bold', va='top')
fig.text((LM + RM) / 2.0, 0.46,
         'DRD1 · double-AC predictions (cold, no fitting)',
         ha='center', va='top', fontsize=fs.FONT_SIZE, color=fs.COLOR_GS)

plt.show()

# Save outputs next to notebook
fig.savefig(HERE / 'panel_4bc_two_row.png', dpi=300, bbox_inches='tight')
fig.savefig(HERE / 'panel_4bc_two_row.svg', bbox_inches='tight')
fig.savefig(HERE / 'panel_4bc_two_row.pdf', bbox_inches='tight')
print(f'\\nSaved: panel_4bc_two_row.png/.svg/.pdf')
print(f'Figure size: {W_CM} × {H_CM} cm')"""),

    md("""## 8. Summary of fit/predict performance

| Panel              | Status   | R²    | RMS  |
|--------------------|----------|-------|------|
| WT (siNT)          | fit      | 0.97  | 0.06 |
| AC6 only           | fit      | 0.98  | 0.04 |
| AC7 only           | fit      | 0.99  | 0.03 |
| AC9 only           | fit      | 0.55  | 0.04 |
| None (Triple)      | fit      | −0.26 | 0.04 |
| AC6+AC7 (predict)  | PREDICT  | 0.98  | 0.05 |
| AC6+AC9 (predict)  | PREDICT  | 0.95  | 0.08 |
| AC7+AC9 (predict)  | PREDICT  | 0.94  | 0.05 |

**Headline**: 3 of 3 doubles predicted cold at R² > 0.93.

## Notes

- AC9-only's R²=0.55 reflects qPCR retention noise in the siAC6+7 pool (AC7 retention 0.62 measured but model wants ~0.35; see Phase D7 Bayesian variant in main project tree).
- Triple's negative R² is a small-variance artifact — RMS=0.04 is fine in absolute terms.
- The two architecturally locked components (Fig 2c receptor binding + FSK-calibrated cAMPing1 sensor) are independent of this dataset, providing genuine predictive validation."""),
]

nb = {
    'cells': cells,
    'metadata': {
        'kernelspec': {
            'display_name': 'Python 3',
            'language': 'python',
            'name': 'python3',
        },
        'language_info': {
            'name': 'python',
            'version': '3.11',
        },
    },
    'nbformat': 4,
    'nbformat_minor': 5,
}

with open(NB, 'w') as f:
    json.dump(nb, f, indent=1)
print(f'Wrote {NB}')
