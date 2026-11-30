#!/usr/bin/env python3
"""
Striatal MSN AC-profile figure. Every panel shares ONE x-axis (CPM), so a
bar of a given length means the same expression level in every panel —
no scale discrepancy between panels.

Generates two figures:
    dr_ac_core_vs_variable_striatal.{png,svg}  — DRD | AC core | AC variable
    dr_ac_core_variable_adora_striatal.{png,svg} — + ADORA panel

Run from this folder:
    python dr_ac_core_vs_variable.py
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
# Keep text as real <text> elements in the SVG (editable in Illustrator,
# not exploded into per-letter paths).
plt.rcParams['svg.fonttype'] = 'none'

HERE = Path(__file__).resolve().parent
# Resolve the per-cell parquet relative to the deposit root (.project_root sentinel).
_PARQUET = next((_r / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet"
                for _r in [HERE, *HERE.parents] if (_r / ".project_root").exists()),
               HERE / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet")
PARQUET = _PARQUET
if not PARQUET.exists():
    PARQUET = _PARQUET

DRDS        = ['DRD1', 'DRD2']
# ADCY3 dropped — Ca2+/calmodulin-driven, not part of the Gs/Gi story.
CORE_AC     = ['ADCY5', 'ADCY9']
VARIABLE_AC = ['ADCY1', 'ADCY2']
# ADCY6 dropped — negligible in striatal MSNs (~0.2 CPM), clutters the panel.
MINOR_AC    = ['ADCY3', 'ADCY4', 'ADCY6', 'ADCY7', 'ADCY8', 'ADCY10']
# Only the two striatally-relevant adenosine receptors: A1 (Gi) and A2A (Gs).
ADORAS      = ['ADORA1', 'ADORA2A']
ALL_AC      = CORE_AC + VARIABLE_AC + MINOR_AC

TARGETS = [
    ('direct pathway medium spiny neuron',   'caudate nucleus',   'dMSN Cd'),
    ('direct pathway medium spiny neuron',   'putamen',           'dMSN Put'),
    ('indirect pathway medium spiny neuron', 'caudate nucleus',   'iMSN Cd'),
    ('indirect pathway medium spiny neuron', 'putamen',           'iMSN Put'),
    ('medium spiny neuron',                  'caudate nucleus',   'eMSN Cd'),
    ('medium spiny neuron',                  'putamen',           'eMSN Put'),
]

DRD_COLORS = {'DRD1': '#E8792B', 'DRD2': '#2E75B6'}
CORE_COLORS = {
    'ADCY5': '#f4a8a8',   # pink (dominant)
    'ADCY9': '#1f99a1',   # teal
}
VAR_COLORS = {
    'ADCY1': '#1f4280',   # deep blue
    'ADCY2': '#9b8fc7',   # lavender
}
ADORA_COLORS = {
    'ADORA1':  '#2E75B6',   # Gi — blue
    'ADORA2A': '#E8792B',   # Gs — orange
}

# ── Load ─────────────────────────────────────────────────────────────────────
print('Loading...', flush=True)
table = pq.read_table(str(PARQUET),
                      columns=['cell_type','tissue','total_umi']
                              + DRDS + ALL_AC + ADORAS)
msn_types = pa.array(['direct pathway medium spiny neuron',
                       'indirect pathway medium spiny neuron',
                       'medium spiny neuron'])
striatal = pa.array(['caudate nucleus', 'putamen', 'nucleus accumbens'])
table = table.filter(pc.and_(
    pc.is_in(table['cell_type'], value_set=msn_types),
    pc.is_in(table['tissue'], value_set=striatal),
))
df = table.to_pandas()
del table
print(f'  {len(df):,} cells', flush=True)

def cpm_per_group(sub, genes):
    if len(sub) == 0:
        return {g: 0 for g in genes}
    total = sub['total_umi'].clip(lower=1).to_numpy()
    return {g: float((sub[g].to_numpy() / total * 1e6).mean()) for g in genes}

rows = []
for ct, tis, short in TARGETS:
    sub = df[(df['cell_type'] == ct) & (df['tissue'] == tis)]
    if len(sub) < 50:
        continue
    vals = {}
    for grp in (DRDS, CORE_AC, VARIABLE_AC, ADORAS):
        vals.update(cpm_per_group(sub, grp))
    vals['core_total'] = sum(vals[a] for a in CORE_AC)
    rows.append({'label': short, 'n': len(sub), **vals})
pb = pd.DataFrame(rows).set_index('label')

# ── Plotting ─────────────────────────────────────────────────────────────────
# Panel spec: (stack_order, color_dict, title)
PANEL_DRD  = (['DRD1', 'DRD2'], DRD_COLORS, 'Dopamine receptors')
PANEL_CORE = (['ADCY5', 'ADCY9'], CORE_COLORS, 'AC core')
PANEL_VAR  = (['ADCY1', 'ADCY2'], VAR_COLORS, 'AC variable')
PANEL_ADO  = (['ADORA1', 'ADORA2A'], ADORA_COLORS, 'Adenosine receptors')

# Low-expression panels get half the width of the full panels (their CPM
# range is far smaller, so a full-width panel would be mostly empty space).
NARROW_PANELS = {'AC variable', 'Adenosine receptors'}

def make_figure(panels, out_name, figwidth):
    n = len(panels)
    fig = plt.figure(figsize=(figwidth, 5.6))
    width_ratios = [0.5 if title in NARROW_PANELS else 1.0
                    for (_, _, title) in panels]
    gs = fig.add_gridspec(1, n, width_ratios=width_ratios, wspace=0.18,
                           left=0.085, right=0.98, top=0.86, bottom=0.13)
    axes = [fig.add_subplot(gs[0, k]) for k in range(n)]
    y = np.arange(len(pb))

    for k, (order, colors, title) in enumerate(panels):
        ax = axes[k]
        left = np.zeros(len(pb))
        for g in order:
            ax.barh(y, pb[g], left=left, color=colors[g],
                    edgecolor='white', linewidth=0.4,
                    label=g.replace('ADCY', 'AC'))
            left = left + pb[g].values
        ax.set_xlim(0, float(left.max()) * 1.12)
        ax.set_title(title, fontsize=12)
        ax.set_xlabel('CPM', fontsize=10)
        ax.set_yticks(y)
        if k == 0:
            ax.set_yticklabels(list(pb.index), fontsize=11)
        else:
            ax.set_yticklabels([])
        ax.legend(fontsize=12, loc='lower right')
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        ax.invert_yaxis()

    fig.suptitle('Striatal MSN expression profiles: '
                 'shared AC core, cell-type-specific variable ACs',
                 fontsize=12.5, y=0.97)
    out_png = HERE / out_name
    fig.savefig(out_png, dpi=200, bbox_inches='tight')
    fig.savefig(out_png.with_suffix('.svg'), bbox_inches='tight')
    plt.close(fig)
    print(f'Saved {out_png}')

# Figure 1: DRD | AC core | AC variable (half-width)
# figwidth scaled so the full panels keep their size: 14 * 2.5/3
make_figure([PANEL_DRD, PANEL_CORE, PANEL_VAR],
            'dr_ac_core_vs_variable_striatal.png', figwidth=11.7)

# Figure 2: DRD | AC core | AC variable (half) | ADORA (half)
# figwidth scaled so the full panels keep their size: 18 * 3/4
make_figure([PANEL_DRD, PANEL_CORE, PANEL_VAR, PANEL_ADO],
            'dr_ac_core_variable_adora_striatal.png', figwidth=13.5)

print('\n=== CPM summary ===')
cols = ['n'] + DRDS + CORE_AC + VARIABLE_AC + ADORAS
print(pb[cols].round(1).to_string())
