"""Figure 6A - dopamine receptor, adenylyl cyclase and adenosine receptor
expression by MSN subclass, from the CellxGene Census striatal data.

Six MSN populations (dMSN/iMSN/eMSN x caudate/putamen) by four expression
strips: dopamine receptors, AC core, AC variable, adenosine receptors.
Canvas 18 x 4.5 cm (Nature Communications full width), Arial 7 pt via
figure_style.py, thin black borders on every bar segment.

Colourblind-safe palette for the four AC colours; the Gs-orange and Gi-blue
receptor convention is unchanged.

Usage:
  python3 -I panel_A_composition_CB.py              all donors -> Fig6_A_composition.*
  python3 -I panel_A_composition_CB.py --controls   neurotypical controls only

The donor table ships in data/donor_disease.csv.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc

# ─── Project paths + shared style ────────────────────────────────────
_cur = Path(__file__).resolve().parent
for _p in [_cur, *_cur.parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared"))
        sys.path.insert(0, str(_p / "_shared" / "src"))
        PROJECT_ROOT = _p
        break

import figure_style as fs  # noqa

PARQUET = PROJECT_ROOT / "per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet"
DONOR_DISEASE = Path(__file__).resolve().parent / "data" / "donor_disease.csv"
CONTROLS_ONLY = "--controls" in sys.argv

# Keep text editable in the SVG
plt.rcParams['svg.fonttype'] = 'none'
fs.apply_style()
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42})

# ─── Gene panels ─────────────────────────────────────────────────────
DRDS        = ['DRD1', 'DRD2']
CORE_AC     = ['ADCY5', 'ADCY9']
VARIABLE_AC = ['ADCY1', 'ADCY2']
ADORAS      = ['ADORA1', 'ADORA2A']
ALL_GENES   = DRDS + CORE_AC + VARIABLE_AC + ADORAS

DRD_COLORS = {'DRD1': '#E8792B', 'DRD2': '#2E75B6'}
# Gi-blue convention is preserved for the receptors: DRD1 and ADORA2A are Gs-coupled,
# DRD2 and ADORA1 Gi-coupled. Only the two AC panels changed.
# Worst within-panel dE across normal/protanopia/deuteranopia: 84.6, from 20.4.
CORE_COLORS = {
    'ADCY5': '#F0E442',
    'ADCY9': '#66CCEE',
}
VAR_COLORS = {
    'ADCY1': '#332288',
    'ADCY2': '#B82E1E',
}
ADORA_COLORS = {
    'ADORA1':  '#2E75B6',
    'ADORA2A': '#E8792B',
}

# ─── Targets: 6 MSN populations ──────────────────────────────────────
TARGETS = [
    ('direct pathway medium spiny neuron',   'caudate nucleus',   'dMSN Cd'),
    ('direct pathway medium spiny neuron',   'putamen',           'dMSN Put'),
    ('indirect pathway medium spiny neuron', 'caudate nucleus',   'iMSN Cd'),
    ('indirect pathway medium spiny neuron', 'putamen',           'iMSN Put'),
    ('medium spiny neuron',                  'caudate nucleus',   'eMSN Cd'),
    ('medium spiny neuron',                  'putamen',           'eMSN Put'),
]

# ─── Load + compute CPM per (cell_type, region) ──────────────────────
print(f'Loading {PARQUET.name}...', flush=True)
table = pq.read_table(str(PARQUET),
                      columns=['cell_type', 'tissue', 'donor_id', 'total_umi'] + ALL_GENES)
msn_types = pa.array(['direct pathway medium spiny neuron',
                      'indirect pathway medium spiny neuron',
                      'medium spiny neuron'])
striatal = pa.array(['caudate nucleus', 'putamen'])
table = table.filter(pc.and_(
    pc.is_in(table['cell_type'], value_set=msn_types),
    pc.is_in(table['tissue'], value_set=striatal),
))
df = table.to_pandas()
del table
print(f'  {len(df):,} MSN cells', flush=True)

COHORT = 'all donors'
if CONTROLS_ONLY:
    dis = pd.read_csv(DONOR_DISEASE)[['donor_id', 'disease']].drop_duplicates()
    assert dis['donor_id'].is_unique, 'a donor_id carries two disease labels'
    df = df.merge(dis, on='donor_id', how='left')
    unlabelled = df['disease'].isna().sum()
    assert unlabelled == 0, f'{unlabelled} nuclei have no disease label'
    before = len(df)
    df = df[df['disease'] == 'normal'].copy()
    COHORT = 'neurotypical control donors only'
    print(f'  --controls: {before:,} -> {len(df):,} cells, '
          f'{df.donor_id.nunique()} donors', flush=True)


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
    rows.append({'label': short, 'n': len(sub), **vals})

pb = pd.DataFrame(rows).set_index('label')
print(f'  {len(pb)} populations', flush=True)

# ─── Figure layout ───────────────────────────────────────────────────
# Strip spec: (stack_order, color_dict, title, width_ratio)
PANELS = [
    (DRDS,        DRD_COLORS,   'Dopamine receptors',    1.4),
    (CORE_AC,     CORE_COLORS,  'AC core',               1.4),
    (VARIABLE_AC, VAR_COLORS,   'AC variable',           0.7),
    # ratio 0.7 -> 1.0: at 0.7 the "Adenosine receptors" title is wider than its axis and
    # overflowed the right edge of the canvas, where savefig clipped it.
    (ADORAS,      ADORA_COLORS, 'Adenosine receptors',   1.0),
]

W_CM, H_CM = 18.0, 4.5  # Nature Comms full width is 180 mm
fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))
gs = fig.add_gridspec(
    1, len(PANELS),
    width_ratios=[p[3] for p in PANELS],
    wspace=0.12,
    left=0.07, right=0.985, top=0.86, bottom=0.20,
)
axes = [fig.add_subplot(gs[0, k]) for k in range(len(PANELS))]
y = np.arange(len(pb))

BORDER_W = 0.35  # thin black border on every bar segment

for k, (order, colors, title, _) in enumerate(PANELS):
    ax = axes[k]
    left = np.zeros(len(pb))
    for g in order:
        ax.barh(y, pb[g], left=left,
                color=colors[g],
                edgecolor='black', linewidth=BORDER_W,
                label=g.replace('ADCY', 'AC'))
        left = left + pb[g].values
    ax.set_xlim(0, float(left.max()) * 1.12)
    ax.set_title(title, fontsize=fs.FONT_SIZE, pad=3)
    ax.set_xlabel('CPM', fontsize=fs.FONT_SIZE)
    ax.set_yticks(y)
    if k == 0:
        ax.set_yticklabels(list(pb.index))
    else:
        ax.set_yticklabels([])
    ax.legend(fontsize=fs.FONT_SIZE - 1.5, loc='lower right',
              frameon=False, handlelength=1.0, handletextpad=0.4,
              borderpad=0.2)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.invert_yaxis()

# ─── Export ──────────────────────────────────────────────────────────
stem = 'Fig6_A_composition' + ('_controls' if CONTROLS_ONLY else '')
out = Path(__file__).resolve().parent / stem
for ext in ('svg', 'png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
print(f'Saved: {out}.{{svg,png,pdf}}')

print(f'\n=== CPM summary  [{COHORT}] ===')
cols = ['n'] + ALL_GENES
print(pb[cols].round(1).to_string())
