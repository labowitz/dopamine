#!/usr/bin/env python3
"""
ADCY5 gain-of-function: a receptor co-expression toy model
==========================================================
Setup (same framing as thesis Fig 2.6 panel e): a fixed, SATURATING ligand
stimulus, with cells differing in how much of each receptor they express. The
x and y axes are receptor EXPRESSION levels (not occupancy); every receptor is
fully occupied because the ligand is saturating. Each heatmap therefore reads
as a receptor co-expression map: what cAMP a cell makes given how much of a
Gs-coupled and a Gi-coupled receptor it co-expresses.

Stimulus per cell type:
  dMSN, iMSN : saturating dopamine + saturating adenosine (a saturating combo)
  eMSN       : saturating dopamine (it drives both DRD1 and DRD2)

Hypothesis (Jan): an AC5 GoF mutation that makes AC5 behave like AC7 converts
the Gi-coupled receptor from a brake into an accelerator. The cAMP peak then
moves onto cells that CO-EXPRESS a Gs and a Gi receptor: the GoF runaway is
co-expression-gated, because the Gi receptor is what supplies the Gbeta-gamma
that an AC7-like enzyme needs.

Readout is RAW cAMP drive, with NO saturating sensor. The cAMPing1 sensor used
in the Fig 2.6 combo experiments saturates at high Gs-receptor expression and
would mask both the WT DRD2 brake and the GoF runaway (the combo data confirm
this: WT high-DRD1 reads flat at 100 uM dopamine but shows the DRD2 brake
clearly at 100 nM). Raw cAMP is also the dyskinesia-relevant quantity (PKA).

THIS IS A TOY MODEL. It mirrors the structure of the Fig 2.6 operational model
(per-AC Hill curves, a Gai term, a Gbeta-gamma term, F-fraction mixing), but
the AC-module parameters are HAND-TUNED to reproduce the qualitative AC6-vs-AC7
behavior. They are NOT fitted. AC5/AC2/AC9 in MSNs are different proteins from
the AC6/AC7/AC9 fitted in CHO, and the GoF mutant is in no dataset, so this is
mechanistic illustration, not quantitative prediction.

Figure style matches Fig 2.6 panel e: viridis, discrete bins, gray frames,
Arial 7pt, rounded column-title boxes, thin vertical colorbar.

The flip figure shows WT vs full-AC7-like GoF, each panel scaled to its own
range (qualitative): the cAMP peak migrates from cells expressing the Gs
receptor alone (bottom-right) to cells co-expressing both receptors
(top-right). The corner-summary bar chart keeps the quantitative three-state
decomposition (WT, Gai-loss, full AC7).

Cell-type wiring (Gs receptor on x, Gi receptor on y; the Gi-coupled receptor
is the dominant Gbeta-gamma source):
  dMSN : DRD1 (Gs)     x  ADORA1 (Gi)
  iMSN : ADORA2A (Gs)  x  DRD2 (Gi)
  eMSN : DRD1 (Gs)     x  DRD2 (Gi)

Run from this folder:
    python ac5_gof_costim_toymodel.py
"""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

# ── Figure style (mirrors Fig 2.6 figure_style.apply_style) ───────────────────
mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 7,
    'axes.labelsize': 7,
    'axes.titlesize': 7,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'axes.linewidth': 0.5,
    'svg.fonttype': 'none',     # editable <text> in SVG
    'pdf.fonttype': 42,
    'figure.dpi': 150,
})
COLOR_GS = '#E8792B'   # orange, Gs family
COLOR_GI = '#2E75B6'   # blue, Gi/o family

HERE = Path(__file__).resolve().parent

# ── AC pool composition (CPM, striatal MSN pseudobulks, caudate) ──────────────
# Gs/Gi-relevant ACs only. AC1/AC3 excluded (Ca2+/calmodulin-driven).
AC_CPM = {
    'dMSN': {'AC5': 729.7, 'AC2': 15.1, 'AC9': 213.0},
    'iMSN': {'AC5': 763.3, 'AC2':  4.4, 'AC9': 212.3},
    'eMSN': {'AC5': 691.9, 'AC2': 98.0, 'AC9': 169.6},
}

def fractions(d):
    tot = sum(d.values())
    return {k: v / tot for k, v in d.items()}

AC_FRAC = {ct: fractions(d) for ct, d in AC_CPM.items()}

# ── Cell-type receptor wiring ────────────────────────────────────────────────
WIRING = {
    'dMSN': {'gs': 'DRD1',    'gi': 'ADORA1'},
    'iMSN': {'gs': 'ADORA2A', 'gi': 'DRD2'},
    'eMSN': {'gs': 'DRD1',    'gi': 'DRD2'},
}

# ── Toy-model parameters (HAND-TUNED, illustrative, not a fit) ────────────────
H      = 1.5     # Hill coeff, Gs occupancy -> AC drive
KM     = 0.40    # half-max Gs occupancy (shared by all AC modules)
VMAX6  = 1.00    # AC6-like Gs-stimulated capacity
VMAX7  = 1.00    # AC7-like Gs-stimulated capacity (matched to AC6 so WT->GoF
                 #   is purely the regulation switch, not a capacity gain)
VMAX9  = 0.15    # AC9 weak background
BASAL  = 0.05    # basal cAMP synthesis (all modules)
KI6    = 0.35    # Gai half-inhibition occupancy (AC6-like)
HI     = 1.5     # Hill coeff, Gai inhibition
AGBG   = 6.0     # Gbeta-gamma amplification strength (AC7-like). Calibrated so a
                 #   SMALL AC7-like fraction potently drives the co-expression
                 #   corner. In the Fig 2.6 combo data ~11% AC7 lifts the high
                 #   D1+D2 corner ~3.7x (AC6+AC7 corner 0.71 vs AC6-only 0.19).
                 #   At this value the eMSN's ~10% native AC2 brings its WT
                 #   corner up to ~the Gs-receptor-only edge, while dMSN/iMSN
                 #   (~0.4-1.6% AC2) stay braked in WT.
HB     = 1.2     # Hill coeff, Gbeta-gamma amplification

# No saturating sensor: the readout is RAW cAMP drive. The cAMPing1 sensor used
# in the Fig 2.6 combo experiments saturates at high Gs-receptor expression and
# would mask both the WT DRD2 brake and the GoF runaway (confirmed in the combo
# data: WT high-DRD1 reads flat at 100 uM dopamine but shows the brake clearly
# at 100 nM). Raw cAMP is also the dyskinesia-relevant quantity (drives PKA).

def hill(x, km, n):
    x = np.asarray(x, dtype=float)
    return x ** n / (x ** n + km ** n)

def ac6_like(S, I, gai=True):
    """WT AC5: Gs-stimulated, Gai-inhibited (divisive), Gbeta-gamma-neutral."""
    drive = VMAX6 * hill(S, KM, H)
    if gai:
        drive = drive / (1.0 + (np.asarray(I, float) / KI6) ** HI)
    return BASAL + drive

def ac7_like(S, Bg):
    """AC7 / GoF AC5: Gs-stimulated, Gai-insensitive, Gbeta-gamma-amplified.

    The (1 + AGBG*Bg) factor multiplies the Gs-dependent term, so Gbeta-gamma
    alone (S = 0) does nothing: a conditional coincidence detector.
    """
    return BASAL + VMAX7 * hill(S, KM, H) * (1.0 + AGBG * np.asarray(Bg, float) ** HB)

def ac9(S):
    """Weak Gs-stimulated background, Gai-insensitive."""
    return BASAL + VMAX9 * hill(S, KM, H)

def total_camp(ct, S, I, Bg, ac5_state):
    """F-weighted integrated cAMP for a cell type.

    ac5_state : 'WT'       -> AC5 = AC6-like (Gai-inhibited)
                'gai_loss' -> AC5 = AC6-like with the Gai term removed
                'full_ac7' -> AC5 = AC7-like (Gai-insensitive + Gbeta-gamma)
    The endogenous AC2 slice is AC7-like in every state.
    """
    f = AC_FRAC[ct]
    if ac5_state == 'WT':
        ac5 = ac6_like(S, I, gai=True)
    elif ac5_state == 'gai_loss':
        ac5 = ac6_like(S, I, gai=False)
    elif ac5_state == 'full_ac7':
        ac5 = ac7_like(S, Bg)
    else:
        raise ValueError(ac5_state)
    return f['AC5'] * ac5 + f['AC2'] * ac7_like(S, Bg) + f['AC9'] * ac9(S)

# ── Receptor co-expression grid (coarse discrete bins, Fig 2.6 panel-e) ──────
# Axes are receptor EXPRESSION level (normalized 0->1). The ligand is fixed and
# saturating, so each receptor's occupancy is maximal and its drive scales with
# how much of that receptor the cell expresses.
N_BINS = 9
edges  = np.linspace(0.0, 1.0, N_BINS + 1)
cen    = 0.5 * (edges[:-1] + edges[1:])
RS, RI = np.meshgrid(cen, cen)        # RS = Gs-receptor expression (x)
                                      # RI = Gi-receptor expression (y)
BG = RI                               # Gbeta-gamma scales with Gi-receptor level

CT_ORDER = ['dMSN', 'iMSN', 'eMSN']
STATES   = ['WT', 'gai_loss', 'full_ac7']
COL_TITLES = {
    'WT':       'WT\n(intact AC5)',
    'gai_loss': 'GoF AC5\n(Gαi-loss only)',
    'full_ac7': 'GoF AC5\n(full AC7-like)',
}

def grids_for(ct):
    """Raw integrated cAMP per state (no sensor, no saturation ceiling)."""
    return {st: total_camp(ct, RS, RI, BG, st) for st in STATES}

# ── Flip figure: WT vs full-AC7, each panel scaled to its own range ───────────
# Per-panel min-max scaling makes the figure QUALITATIVE: every panel uses the
# full viridis range, so the WT panel is just as colourful as the GoF panel.
# What you read off is WHERE the cAMP peak sits, not how big it is. The peak
# migrating from the bottom-right (Gs alone) to the top-right (Gs + Gi
# co-stimulation) is the switch.
def make_flip_figure(data):
    flip_states = ['WT', 'full_ac7']
    cmap = plt.get_cmap('viridis').copy()
    norm = mcolors.Normalize(vmin=0.0, vmax=1.0)

    fig = plt.figure(figsize=(5.6, 7.2))

    plot_left, plot_right = 0.215, 0.795
    plot_top,  plot_bot   = 0.870, 0.105
    plot_w = plot_right - plot_left
    plot_h = plot_top - plot_bot

    col_stride = plot_w / 2.0
    col_gap    = col_stride * 0.07
    col_w      = col_stride - col_gap
    row_stride = plot_h / 3.0
    row_h      = row_stride * 0.76
    row_gap    = row_stride - row_h

    im = None
    for r, ct in enumerate(CT_ORDER):
        w = WIRING[ct]
        block_top = plot_top - r * row_stride
        panel_bot = block_top - row_h
        for c, st in enumerate(flip_states):
            col_left = plot_left + c * col_stride
            ax = fig.add_axes([col_left, panel_bot, col_w, row_h])
            grid = data[ct][st]
            gmin, gmax = float(grid.min()), float(grid.max())
            grid_n = (grid - gmin) / (gmax - gmin)   # per-panel min-max scaling
            im = ax.imshow(grid_n, origin='lower', extent=[0, 1, 0, 1],
                           aspect='auto', cmap=cmap, norm=norm,
                           interpolation='nearest')
            ax.set_xticks([]); ax.set_yticks([])
            ax.tick_params(left=False, bottom=False)
            for sp in ax.spines.values():
                sp.set_visible(True)
                sp.set_edgecolor('#bbb')
                sp.set_linewidth(0.5)
            if r == 0:
                ax.set_title(COL_TITLES[st], fontsize=7, pad=4, color='#222',
                             bbox=dict(boxstyle='round,pad=0.25', fc='#ececec',
                                       ec='#999', lw=0.4))
            if c == 0:
                ax.set_ylabel(f'{w["gi"]} expression', color=COLOR_GI,
                              fontsize=7, labelpad=3)

        # per-row x-axis label (Gs receptor, orange) and cell-type label
        row_xc = plot_left + (col_stride + col_w) / 2.0
        fig.text(row_xc, panel_bot - row_gap / 2.0, f'{w["gs"]} expression',
                 ha='center', va='center', color=COLOR_GS, fontsize=7)
        fig.text(0.065, (block_top + panel_bot) / 2.0, ct, ha='center',
                 va='center', rotation=90, fontweight='bold', fontsize=9,
                 color='#222')

    # colorbar (qualitative: low -> high within each panel)
    cax = fig.add_axes([0.825, plot_bot + plot_h * 0.18, 0.026, plot_h * 0.64])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label('relative cAMP  (per panel)', fontsize=6.5, labelpad=3)
    cb.set_ticks([0.0, 1.0])
    cb.ax.set_yticklabels(['low', 'high'])
    cb.ax.tick_params(labelsize=6, length=2)

    fig.text((plot_left + plot_right) / 2, 0.955,
             'ADCY5 GoF flips the cAMP peak onto co-expressing cells',
             ha='center', va='center', fontsize=8, color='#1a1a1a')
    fig.text((plot_left + plot_right) / 2, 0.928,
             'saturating ligand; axes = receptor expression; '
             'raw cAMP, no sensor ceiling; each panel self-scaled',
             ha='center', va='center', fontsize=6.5, color='#777')

    stem = 'ac5_gof_costim_flip'
    fig.savefig(HERE / f'{stem}.png', dpi=300)
    fig.savefig(HERE / f'{stem}.svg')
    plt.close(fig)
    print(f'Saved {HERE / stem}.png / .svg')

# ── Corner-value summary (quantitative punchline) ────────────────────────────
def make_corner_summary(raw_data):
    fig, ax = plt.subplots(1, 1, figsize=(4.7, 3.2))
    fig.subplots_adjust(left=0.145, right=0.97, top=0.80, bottom=0.13)
    state_colors = ['#5b8fb0', '#e0a458', '#c1422e']
    titles = ['WT (intact AC5)', 'GoF: Gαi-loss', 'GoF: full AC7-like']
    x = np.arange(len(CT_ORDER))
    bw = 0.26

    for j, st in enumerate(STATES):
        vals = [raw_data[ct][st][-1, -1] for ct in CT_ORDER]
        ax.bar(x + (j - 1) * bw, vals, bw, color=state_colors[j],
               label=titles[j], edgecolor='white', linewidth=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(CT_ORDER, fontsize=8)
    ax.set_ylabel('raw cAMP drive (a.u.)', fontsize=7.5)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=7, length=2)
    ax.legend(fontsize=6.5, loc='upper left', frameon=False)

    fig.text(0.5, 0.93, 'cAMP in cells co-expressing both receptors at high level',
             ha='center', fontsize=8.5, color='#1a1a1a')
    stem = 'ac5_gof_costim_corner_summary'
    fig.savefig(HERE / f'{stem}.png', dpi=300)
    fig.savefig(HERE / f'{stem}.svg')
    plt.close(fig)
    print(f'Saved {HERE / stem}.png / .svg')

# ── Run ──────────────────────────────────────────────────────────────────────
print('AC pool fractions (AC5 / AC2 / AC9):')
for ct in CT_ORDER:
    f = AC_FRAC[ct]
    print(f'  {ct}:  AC5={f["AC5"]:.3f}  AC2(AC7-like)={f["AC2"]:.3f}  '
          f'AC9={f["AC9"]:.3f}')

raw_data = {ct: grids_for(ct) for ct in CT_ORDER}
make_flip_figure(raw_data)
make_corner_summary(raw_data)

print('\n=== Raw cAMP: co-expression corner vs Gs-receptor-only edge ===')
print(f'{"cell":6s} {"WT Gs-only":>11s} {"WT corner":>10s} {"GoF corner":>11s}'
      f' {"WT corner/edge":>15s} {"GoF/WT fold":>12s}')
for ct in CT_ORDER:
    wt_edge   = raw_data[ct]['WT'][0, -1]        # high Gs receptor, low Gi
    wt_corner = raw_data[ct]['WT'][-1, -1]       # high Gs + high Gi (co-express)
    gof_corner = raw_data[ct]['full_ac7'][-1, -1]
    print(f'{ct:6s} {wt_edge:11.3f} {wt_corner:10.3f} {gof_corner:11.3f}'
          f' {wt_corner / wt_edge:14.2f} {gof_corner / wt_corner:11.2f}x')
print('\nWT corner/edge ~1  -> the small AC7-like (AC2) fraction holds the')
print('co-expression corner up (eMSN). <1 -> braked (dMSN/iMSN, ~no AC2).')
