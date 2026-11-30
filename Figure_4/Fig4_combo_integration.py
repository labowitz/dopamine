#!/usr/bin/env python3
"""
Figure 2.5 — DRD1 + DRD2 combined response, data vs three model classes.

Layout (4 rows × 6 cols):
  Row 1  Data (Cit/KO normalized; see Methods §2.8.4)
  Row 2  Simple-additive model  (single-AC; 0 free parameters)
  Row 3  Cooperativity model    (DRD1·DRD2 heterodimer cross-talk γ; 1 param)
  Row 4  Adenylyl cyclase composition (Gai reaches only the AC6 fraction; 0 params)
         Replaced the kappa-competition model on 19 Nov 2026: that model was
         exactly independent of the cyclase fractions by construction.

Columns: 6 dopamine concentrations (0, 10 nM, 100 nM, 1 µM, 10 µM, 100 µM).
The 1 nM column is dropped — its R² is meaningless because data variance
at 1 nM DA is tiny (only DRD2 engages at low affinity Kd).

Each model heatmap is annotated with its per-concentration R². The
zero-DA columns are intentionally unannotated (low data variance makes
R² unstable there).

Layout decisions:
  • No row labels — model schematics composited in Affinity on the left.
  • SNAP-DRD2 axis label on left (vertical, blue), HALO-DRD1 on bottom
    (horizontal, orange). Both axes are log10-scaled flow cytometry units.
  • Horizontal colorbar at the very bottom, beneath the HALO-DRD1 label.

Key model fix (2026-05):
  Y0_BASAL was previously hard-coded to 0.098 in combo_model.py, a value
  that did not match any DRD1 fit. After patching `three_ac_layer.py` and
  the cooperativity model in `generate_fig3_v3.py` to use
  `params_gs.get('y0', Y0_BASAL)` (the live DRD1 fit's y0 = 0.142),
  pooled R² improved across the board:

      Additive       0.46  →  0.55  (+0.09)
      Cooperativity  0.68  →  0.75  (+0.07)
      AC composition 0.82 (0 params, replaced the kappa model 19 Nov 2026)

  κ itself shrank ~3× (0.020 → 0.0064) because part of its original value
  was absorbing baseline misfit — consistent with the κ_reattribution
  story documented in `docs/kappa_reattribution_2026-04.md`.

Outputs (in this folder):
  Fig4_combo_integration.png
  Fig4_combo_integration.svg

Reproducing:
  python Fig4_combo_integration.py

Dependencies: shares the upstream data pipeline with the rest of Fig 2.5
(`Fig2_5/data_pipeline/generate_fig3_v3.py`), exec'd up to the
'# 9. MAIN FIGURE' marker.
"""
import os
import sys
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from pathlib import Path

# -- Project-root path setup via paths.py --
SCRIPT_DIR = os.path.abspath(os.path.dirname(__file__))
for _p in [Path(SCRIPT_DIR).resolve(), *Path(SCRIPT_DIR).resolve().parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        break

import paths as P
import three_ac_layer as _tal
from figure_style import (
    apply_style, cm_to_inch,
    FONT_SIZE, FULL_WIDTH_CM, COLOR_DRD1, COLOR_DRD2,
)
apply_style()

HERE = Path(__file__).resolve().parent
FIG3_SCRIPT = P.fig_dir("2.5") / "data_pipeline" / "generate_fig3_v3.py"

# qPCR-measured AC isoform fractions (Apr 6-7 2026, WT = siNT, n = 7 runs;
# docs/MODEL_PARAMETERS.txt). NB these are also set in the pipeline this script
# exec's below, which would otherwise overwrite them.
F_AC6, F_AC7, F_AC9 = 0.656, 0.113, 0.231
_tal.F_AC6, _tal.F_AC7, _tal.F_AC9 = F_AC6, F_AC7, F_AC9

# ── Bootstrap data pipeline ──
text = FIG3_SCRIPT.read_text()
for marker in ['# 9. MAIN FIGURE', '# 7. MAIN FIGURE', '# MAIN FIGURE']:
    if marker in text:
        cut = text.index(marker); break
else:
    cut = len(text)

# Patch v3's relative DATA/SRC paths so the bundle runs regardless of
# the Fig2_5 symlinks (which can break across sandbox/cowork sessions).
v3_src = text[:cut]
v3_src = v3_src.replace(
    "DATA = ROOT / 'DataGated_npy'",
    f"DATA = Path(r'{P.DATA_GATED_DIR}')"
)
v3_src = v3_src.replace(
    "SRC  = ROOT / 'src'",
    f"SRC  = Path(r'{P.SRC_DIR}')"
)
fake_file = str(FIG3_SCRIPT.parent / 'generate_fig3_v3.py')
ns = {'__name__': '__panel__', '__file__': fake_file}
exec(compile(v3_src, str(FIG3_SCRIPT), 'exec'), ns)

# Pull pipeline outputs
concs               = ns['concs']
pea_edges           = ns['pea_edges']
apc_edges           = ns['apc_edges']
hm_data             = ns['hm_data']
grids_single_disp   = ns['grids_single_display']
grids_coop_disp     = ns['grids_coop_display']
# Corrected panel D (19 Nov 2026): cyclase composition, 0 free parameters.
# Was grids_dcomp_display (Model C, kappa), which is exactly independent of
# the cyclase fractions. See model_D_composition in three_ac_layer.py.
grids_dcomp_disp    = ns['grids_dcomp_display']
gamma_fit           = ns['gamma_fit']

r2_0                = ns['r2_0']     # additive (pooled)
r2_G                = ns['r2_G']     # cooperativity (pooled)
r2_D                = ns['r2_D']     # AC composition (pooled, 0 params)

# Per-concentration R²
def r2(data, model):
    mask = np.isfinite(data) & np.isfinite(model)
    d, m = data[mask], model[mask]
    ss_res = np.sum((d - m) ** 2)
    ss_tot = np.sum((d - d.mean()) ** 2)
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan

# Drop 1 nM column
KEEP_IDX = [ci for ci, c in enumerate(concs) if c != 1e-9]
concs_kept = [concs[ci] for ci in KEEP_IDX]
hm_kept     = [hm_data[ci]            for ci in KEEP_IDX]
single_kept = [grids_single_disp[ci]  for ci in KEEP_IDX]
coop_kept   = [grids_coop_disp[ci]    for ci in KEEP_IDX]
dcomp_kept  = [grids_dcomp_disp[ci]   for ci in KEEP_IDX]

r2_single_per = [r2(hm_kept[i], single_kept[i]) for i in range(len(KEEP_IDX))]
r2_coop_per   = [r2(hm_kept[i], coop_kept[i])   for i in range(len(KEEP_IDX))]
r2_dcomp_per  = [r2(hm_kept[i], dcomp_kept[i])  for i in range(len(KEEP_IDX))]

# Trim last PE-A column (sensor saturation artifact)
TRIM = 1
hm_trim     = [g[:, :-TRIM] for g in hm_kept]
single_trim = [g[:, :-TRIM] for g in single_kept]
coop_trim   = [g[:, :-TRIM] for g in coop_kept]
dcomp_trim  = [g[:, :-TRIM] for g in dcomp_kept]
pea_edges_plot = pea_edges[:len(pea_edges) - TRIM]

# ── Figure ──
def fmt_conc(c):
    if c == 0:     return '0'
    if c < 1e-6:   return f'{c*1e9:.0f} nM'
    if c < 1e-3:   return f'{c*1e6:.0f} µM'
    return f'{c*1e3:.0f} mM'

vmin, vmax = 0.0, 0.85
norm = Normalize(vmin=vmin, vmax=vmax)
extent = [pea_edges_plot[0], pea_edges_plot[-1], apc_edges[0], apc_edges[-1]]

ncol = len(concs_kept)
nrow = 4
# Canvas and panel geometry measured from the pre-revision render
# (_superseded/Fig4_combo_integration_separators.svg, 11 May 2026) so the
# heatmap block matches the composited figure exactly:
#   viewBox 405.25 x 375.02 pt, panel 52.34 x 55.04 pt,
#   column gap 9.10 pt (17.4% of panel width), row gap 20.93 pt (38.0%).
WIDTH_CM  = 405.249914 / 72 * 2.54
HEIGHT_CM = 375.017265 / 72 * 2.54
_PANEL_W, _PANEL_H = 52.336126, 55.038373
_GAP_W,   _GAP_H   = 9.104194, 20.928
_X0, _Y0 = 38.462293, 14.518906      # top-left panel, SVG coords
_VBW, _VBH = 405.249914, 375.017265

# figure_style turns on a layout engine through rcParams. A constrained engine
# has adjust_compatible = False, and set_layout_engine('none') only swaps in a
# PlaceHolderLayoutEngine that inherits that flag, so subplots_adjust is then
# silently ignored. The engine therefore has to be absent at creation time.
plt.rcParams['figure.autolayout'] = False
plt.rcParams['figure.constrained_layout.use'] = False

fig, axes = plt.subplots(
    nrow, ncol,
    figsize=(cm_to_inch(WIDTH_CM), cm_to_inch(HEIGHT_CM)),
    squeeze=False,
)

row_grids   = [hm_trim, single_trim, coop_trim, dcomp_trim]
row_r2s     = [None, r2_single_per, r2_coop_per, r2_dcomp_per]

for r in range(nrow):
    for ci in range(ncol):
        ax = axes[r, ci]
        im = ax.imshow(row_grids[r][ci], origin='lower', aspect='auto',
                       cmap='viridis', norm=norm, extent=extent)
        if r == 0:
            ax.set_title(fmt_conc(concs_kept[ci]), pad=2)
        if r > 0 and concs_kept[ci] >= 1e-8:
            ax.annotate(f'R²={row_r2s[r][ci]:.2f}',
                xy=(0.05, 0.95), xycoords='axes fraction',
                ha='left', va='top', color='white',
                fontsize=FONT_SIZE - 1,
                bbox=dict(boxstyle='round,pad=0.1', fc='black', alpha=0.55))
        if r != nrow - 1:
            ax.set_xticklabels([])
        if ci != 0:
            ax.set_yticklabels([])

for r in range(nrow):
    axes[r, 0].tick_params(axis='y', colors=COLOR_DRD2)
for ci in range(ncol):
    axes[nrow - 1, ci].tick_params(axis='x', colors=COLOR_DRD1)

# ── Axis ticks: each receptor in its own detector units, no conversion ───────
# 21 Nov 2026. Several schemes were tried that printed the cross-detector
# conversion on the DRD2 axis (relabelled ticks, a right-hand twin axis, dual
# "raw (equivalent)" labels). All are rejected, and not for appearance.
#
# The conversion subtracts a background, s_SNAP*(APC - APC_bg), so it is
# non-linear in log space. Over this axis it runs
#     raw 2.50 -> 1.83,  2.75 -> 2.97,  3.00 -> 3.39,  3.25 -> 3.71,  3.50 -> 4.00
# i.e. 1.14 decades between the first pair of quarter-steps and 0.29 between the
# last. Axis labels carry an implicit promise that values interpolate between
# ticks; here they do not, so any value read off between ticks is wrong. The
# whole DRD1 range also compresses into a band only 31% of this axis tall
# (raw 2.53 to 3.08), which makes a side-by-side reading look far narrower than
# the data are.
#
# The conversion is therefore stated in the caption, in words, where the
# non-linearity and the detection limit can be described rather than implied.
_ticks = np.array([2.5, 3.0, 3.5])
for r in range(nrow):
    axes[r, 0].set_yticks(_ticks)
    axes[r, 0].set_yticklabels([f'{v:.1f}' for v in _ticks])

# Three x ticks, evenly spaced, the top one near the upper limit of 3.50 so the
# extent of the DRD1 axis is visible.
_xticks = np.array([2.4, 2.9, 3.4])
for ci in range(ncol):
    axes[nrow - 1, ci].set_xticks(_xticks)
    axes[nrow - 1, ci].set_xticklabels([f'{v:.1f}' for v in _xticks])

# ── (retired) paired right-hand axis ─────────────────────────────────────────
# The first version of this change added a second y axis on the right. It
# collided with the pathway schematics that are composited to the right of each
# row block, so the conversion was moved onto the existing left axis instead.
_RIGHT_AXIS = False
if _RIGHT_AXIS:
    # abundance was measured on; the right axis is the SAME rows expressed in the
    # PE-equivalent drive units the models actually use,
    #     tau_DRD2 = s_SNAP * (APC - APC_bg),   s_SNAP = 3.48, APC_bg = 297
    # Nothing is re-binned and no value changes: these are labels on the existing
    # six rows. The lowest two rows sit at or below the APC background, so their
    # converted drive is zero and they are marked as such rather than given a
    # number. They are kept because they are the DRD1-only reference strip, which
    # is what makes the contrast up the y axis readable.
    APC_BG_FIG, S_SNAP_FIG = ns['APC_BG'], ns['ALPHA_SNAP']
    apc_centres = ns['apc_centres']
    _tau_rows = np.maximum((np.asarray(apc_centres) - APC_BG_FIG) * S_SNAP_FIG, 0.0)
    _y_rows = np.log10(np.asarray(apc_centres))

    def _fmt_tau(t):
        # log10, to match the other two axes and so the reader can compare this
        # axis directly against the HALO-DRD1 axis without arithmetic.
        if t <= 0:
            return '< bg'
        return f'{np.log10(t):.2f}'

    for r in range(nrow):
        axr = axes[r, ncol - 1].twinx()
        axr.set_ylim(axes[r, ncol - 1].get_ylim())
        axr.set_yticks(_y_rows)
        axr.set_yticklabels([_fmt_tau(t) for t in _tau_rows],
                            fontsize=FONT_SIZE - 2.5)
        axr.tick_params(axis='y', colors=COLOR_DRD2, length=2, pad=1)
        for s in axr.spines.values():
            s.set_visible(False)

# Axis labels — SNAP on left (auto-positioned), HALO between x-ticks and
# colorbar via supxlabel's y= override.
# raised from 0.055: the canvas is now a fixed size with no tight bbox,
# so the colorbar label has to fit inside it.
_cax = fig.add_axes([0.33, 0.105, 0.34, 0.016])
cbar = fig.colorbar(im, cax=_cax, orientation='horizontal')
cbar.set_label('Normalized cAMP')

# ── row-block titles, separators, and centred axis labels ────────────────────
# Added 21 Nov 2026 so the renderer produces the composited layout directly
# instead of it being rebuilt by hand each time. Positions are read from the
# resolved layout, so they follow the panels rather than being hard-coded.
#
# The third block was "AC Intregration Model" in the submitted composite. The
# model it names was retired (see Fig4_model_selection_RESULTS.md); the panel
# now shows the zero-parameter cyclase-composition model, hence the new name
# and the corrected spelling.
ROW_TITLES = [None,
              'Additive Model\n(simulation)',
              'Cooperative Model\n(simulation)',
              'AC Composition Model\n(simulation)']

# widen the gaps between row blocks so the titles sit in them
assert fig.get_layout_engine() is None, "layout engine still active"
fig.subplots_adjust(
    left=_X0 / _VBW,
    right=(_X0 + ncol * _PANEL_W + (ncol - 1) * _GAP_W) / _VBW,
    top=1 - _Y0 / _VBH,
    bottom=1 - (_Y0 + nrow * _PANEL_H + (nrow - 1) * _GAP_H) / _VBH,
    wspace=_GAP_W / _PANEL_W,
    hspace=_GAP_H / _PANEL_H,
)
fig.canvas.draw()
_pos = [[axes[r, c].get_position() for c in range(ncol)] for r in range(nrow)]
_left = min(p.x0 for p in _pos[0])
_right = max(p.x1 for p in _pos[0])
_xmid = 0.5 * (_left + _right)
_ymid = 0.5 * (_pos[0][0].y1 + _pos[nrow - 1][0].y0)

for r in range(1, nrow):
    gap_top = _pos[r - 1][0].y0
    gap_bot = _pos[r][0].y1
    y_line = gap_bot + 0.82 * (gap_top - gap_bot)
    fig.add_artist(Line2D([_left, _right], [y_line, y_line],
                          color='0.75', lw=0.6, zorder=0))
    # 24 Nov 2026: the label plates were overlapping the panels below them.
    # Smaller type, tighter line spacing and less box padding shrink the plate
    # without moving the separator or changing the figure size.
    fig.text(_xmid, y_line - 0.004, ROW_TITLES[r], ha='center', va='top',
             fontsize=FONT_SIZE - 1.0, linespacing=1.02,
             bbox=dict(boxstyle='square,pad=0.12', fc='0.94', ec='none'))

fig.text(_xmid, _pos[nrow - 1][0].y0 - 0.055,
         'HALO-DRD1 expression (log₁₀ a.u.)',
         ha='center', va='top', color=COLOR_DRD1, fontsize=FONT_SIZE + 1)
fig.text(_left - 0.085, _ymid,
         'SNAP-DRD2 expression (log₁₀ a.u.)',
         ha='center', va='center', rotation=90,
         color=COLOR_DRD2, fontsize=FONT_SIZE + 1)

# (No suptitle in the final figure — composited with model schematics in
# Affinity; uncomment if you want it back.)
# fig.suptitle('DRD1 + DRD2 combined response — data vs three model classes\n'
#              '$\\it{[dopamine]}$')

outpath = HERE / 'Fig4_combo_integration.png'
fig.savefig(outpath, dpi=300)
fig.savefig(outpath.with_suffix('.svg'))
plt.close()

# ── Console summary ──
print(f"\nSaved: {outpath}")
print(f"Saved: {outpath.with_suffix('.svg')}")
print(f"\nFigure: {nrow} rows × {ncol} cols, size = {WIDTH_CM:.1f} × {HEIGHT_CM:.1f} cm")
print(f"\nFitted parameters:")
print(f"  γ (cooperativity)    = {gamma_fit:.3e}")

print(f"\nPooled R² (full grid):")
print(f"  Simple additive       R² = {r2_0:.3f}")
print(f"  Cooperativity (γ)     R² = {r2_G:.3f}")
print(f"  AC composition (0 par) R² = {r2_D:.3f}")
print(f"\nPer-conc R² (1 nM dropped):")
print(f"  {'[DA]':>8s}  {'Additive':>9s}  {'Coop':>7s}  {'AC comp':>8s}")
for i, c in enumerate(concs_kept):
    note = '' if c >= 1e-8 else '  (low-variance; not shown)'
    print(f"  {fmt_conc(c):>8s}  {r2_single_per[i]:>9.3f}  "
          f"{r2_coop_per[i]:>7.3f}  {r2_dcomp_per[i]:>7.3f}{note}")
