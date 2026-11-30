import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.patches import ConnectionPatch
import matplotlib.patches as mpatches

plt.rcParams.update({
    'font.family': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 7,
    'axes.labelsize': 7,
    'axes.titlesize': 7,
    'xtick.labelsize': 6,
    'ytick.labelsize': 6,
})

# ============================================================
# Model — tau_Gs boosted for stronger visible activation
# ============================================================
Kd_DRD1 = 2356e-9
Kd_DRD2 = 257e-9
tau_Gs = 7.0   # was 5.0 → stronger Gs activation
tau_Gi = 2.0
const_DRD1 = 0.02
const_DRD2 = 0.01

DA = np.concatenate([[0], np.logspace(-10, -4, 80)])

def combo(DA, R1, R2):
    rho1 = const_DRD1 + (1-const_DRD1)*DA/(DA+Kd_DRD1)
    rho2 = const_DRD2 + (1-const_DRD2)*DA/(DA+Kd_DRD2)
    Gs = (tau_Gs*R1*rho1)/(1+tau_Gs*R1*rho1)
    Gi = (tau_Gi*R2*rho2)/(1+tau_Gi*R2*rho2)
    return Gs - Gi - Gs*Gi

# ============================================================
# Grid 10x10
# ============================================================
N = 10
R1_vals = np.logspace(-1.5, 1.0, N)
R2_vals = np.logspace(-1.5, 1.0, N)

curves = np.zeros((N, N, len(DA)))
for i in range(N):
    for j in range(N):
        curves[i, j, :] = combo(DA, R1_vals[j], R2_vals[i])

# ============================================================
# Colors
# ============================================================
C_GS = np.array([0.91, 0.47, 0.23])
C_GI = np.array([0.13, 0.44, 0.71])
C_MIX = np.array([0.55, 0.42, 0.69])
C_FLAT = np.array([0.75, 0.75, 0.75])

def get_color(curve):
    pos = max(0, np.max(curve))
    neg = abs(min(0, np.min(curve)))
    amp = pos + neg
    if amp < 0.015:
        return C_FLAT
    sat = min(amp / 0.5, 1.0) ** 0.5
    if pos > 0.03 and neg > 0.03:
        r = pos / (pos + neg)
        balance = 1 - abs(r - 0.5) * 2
        base = C_GS * r + C_GI * (1 - r)
        base = base * (1 - 0.5*balance) + C_MIX * 0.5*balance
    elif pos > neg:
        base = C_GS
    else:
        base = C_GI
    return base * sat + C_FLAT * (1 - sat)

# ============================================================
# Find the "cancellation" cell
# ============================================================
best_flat_ij = (0, 0)
best_flat_amp = 999
for i in range(2, N-2):
    for j in range(2, N-2):
        amp = np.max(np.abs(curves[i, j, :]))
        if amp < best_flat_amp:
            best_flat_amp = amp
            best_flat_ij = (i, j)

print(f"Flattest cell: i={best_flat_ij[0]}, j={best_flat_ij[1]}, max|y|={best_flat_amp:.4f}")

# ============================================================
# Figure: 5.5 cm grid + zoom panels
# ============================================================
cm = 1/2.54
fig_w = 6.0 * cm                   # 6 cm grid portion (was 5.5)
zoom_w = 3.2 * cm                   # keep zoom width as before
total_w = fig_w + zoom_w + 0.6 * cm
fig_h = 5.5 * cm + 0.7 * cm         # original height + 2-line title

fig = plt.figure(figsize=(total_w, fig_h), facecolor='white')

# Title — 2 lines, non-bold, size 7, above the plot area
fig.text(0.54, 0.995,
         'Schematic assay readout: cAMP responses to dopamine\n'
         'at different DRD1–DRD2 co-expression regimes',
         ha='center', va='top', fontsize=7, color='#333',
         linespacing=1.3)

gs_top = gridspec.GridSpec(1, 2, width_ratios=[6.0, 3.2], wspace=0.15,
                           left=0.11, right=0.97, top=0.86, bottom=0.11)

# KEY CHANGE: add spacing between grid cells
gs_grid = gridspec.GridSpecFromSubplotSpec(N, N, subplot_spec=gs_top[0],
                                           wspace=0.15, hspace=0.15)
gs_zoom = gridspec.GridSpecFromSubplotSpec(3, 1, subplot_spec=gs_top[1],
                                           hspace=0.45)

DA_plot = DA.copy()
DA_plot[0] = 1e-11

grid_axes = np.empty((N, N), dtype=object)

for i in range(N):
    for j in range(N):
        row_idx = N - 1 - i
        ax = fig.add_subplot(gs_grid[row_idx, j])
        grid_axes[i, j] = ax

        curve = curves[i, j, :]
        color = get_color(curve)

        ax.semilogx(DA_plot, curve, color=color, linewidth=0.5,
                     solid_capstyle='round')
        ax.axhline(0, color='#EEEEEE', linewidth=0.15, zorder=0)

        ax.set_xlim(1e-11, 1e-4)
        ax.set_ylim(-1.0, 1.0)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_frame_on(False)

# ============================================================
# Gradient bars
# ============================================================
# Get grid bounding box from corner axes to align bars precisely
fig.canvas.draw()
bb_bl = grid_axes[0, 0].get_position()     # bottom-left cell (DRD2=low, DRD1=low)
bb_br = grid_axes[0, N-1].get_position()   # bottom-right cell
bb_tl = grid_axes[N-1, 0].get_position()   # top-left cell

grid_left = bb_bl.x0
grid_right = bb_br.x1
grid_bottom = bb_bl.y0
grid_top = bb_tl.y1

# DRD1 (horizontal) — spans grid width
ax_d1 = fig.add_axes([grid_left, 0.055, grid_right - grid_left, 0.018])
cm1 = LinearSegmentedColormap.from_list('', ['#F0F0F0', '#E8793A'])
ax_d1.imshow(np.linspace(0,1,256).reshape(1,-1), aspect='auto', cmap=cm1)
ax_d1.set_xticks([0, 255])
ax_d1.set_xticklabels(['low', 'high'], fontsize=5.5, color='#333')
ax_d1.set_yticks([])
for s in ax_d1.spines.values(): s.set_color('#CCC'); s.set_linewidth(0.3)

fig.text((grid_left + grid_right) / 2, 0.01, 'DRD1 expression', ha='center',
         fontsize=7, color='#E8793A')

# DRD2 (vertical) — spans grid height
ax_d2 = fig.add_axes([0.05, grid_bottom, 0.018, grid_top - grid_bottom])
cm2 = LinearSegmentedColormap.from_list('', ['#F0F0F0', '#2171B5'])
ax_d2.imshow(np.linspace(0,1,256).reshape(-1,1), aspect='auto', cmap=cm2, origin='lower')
ax_d2.set_yticks([0, 255])
ax_d2.set_yticklabels(['low', 'high'], fontsize=5.5, color='#333')
ax_d2.set_xticks([])
for s in ax_d2.spines.values(): s.set_color('#CCC'); s.set_linewidth(0.3)

fig.text(0.025, 0.53, 'DRD2 expression', ha='center', va='center',
         fontsize=7, color='#2171B5', rotation=90)

# ============================================================
# Zoom panels — top: inhibition, middle: flat, bottom: activation
# Show ACTUAL model curves from highlighted cells
# ============================================================
zoom_inhib_ij = (N-2, 1)
zoom_flat_ij = best_flat_ij
zoom_activ_ij = (0, N//2 + 1)  # bottom row, mid-high DRD1 (avoids high constitutive)

zoom_specs = [
    {'i': zoom_inhib_ij[0], 'j': zoom_inhib_ij[1],
     'label': 'Gi inhibition',
     'accent': '#2171B5'},
    {'i': zoom_flat_ij[0], 'j': zoom_flat_ij[1],
     'label': 'cancellation',
     'accent': '#888888'},
    {'i': zoom_activ_ij[0], 'j': zoom_activ_ij[1],
     'label': 'Gs activation',
     'accent': '#E8793A'},
]

zoom_axes = []
for k, sp in enumerate(zoom_specs):
    ax = fig.add_subplot(gs_zoom[k])
    zoom_axes.append(ax)

    i, j = sp['i'], sp['j']
    curve = curves[i, j, :]
    color = get_color(curve)

    ax.semilogx(DA_plot, curve, color=color, linewidth=1.5,
                solid_capstyle='round')
    ax.axhline(0, color='#CCCCCC', linewidth=0.5, linestyle='--', zorder=0)

    ax.set_xlim(1e-11, 1e-4)
    # Tailored y-limits so each curve fills its panel
    cmin, cmax = np.min(curve), np.max(curve)
    margin = max(0.15, (cmax - cmin) * 0.15)
    if k == 0:  # inhibition
        ax.set_ylim(cmin - margin, max(0.15, cmax + margin))
    elif k == 2:  # activation
        ax.set_ylim(min(-0.15, cmin - margin), cmax + margin)
    else:  # balanced
        ax.set_ylim(-0.35, 0.35)

    ax.set_facecolor(to_rgba(sp['accent'], 0.03))

    for spine in ax.spines.values():
        spine.set_color(sp['accent'])
        spine.set_linewidth(1.5)

    ax.set_title(sp['label'], fontsize=6, color='#444', pad=2, linespacing=1.2)

    # Small ticks signifying DA concentrations, no labels
    ax.set_xticks([1e-9, 1e-8, 1e-7, 1e-6, 1e-5])
    ax.set_xticklabels([], fontsize=5)
    ax.set_yticks([0])
    ax.set_yticklabels([], fontsize=5)
    ax.tick_params(axis='x', length=2.5, width=0.4, colors='#999', pad=1)
    ax.tick_params(axis='y', length=1.5, width=0.3, colors='#BBB', pad=1)

    # [dopamine] label only on bottom panel
    if k == 2:
        ax.set_xlabel('[dopamine]', fontsize=6, color='#666', labelpad=1)

    # Highlight grid cell
    gax = grid_axes[i, j]
    rect = mpatches.FancyBboxPatch(
        (-0.2, -0.2), 1.4, 1.4, boxstyle="round,pad=0.0",
        transform=gax.transAxes, facecolor='none',
        edgecolor=sp['accent'], linewidth=1.8, zorder=10, clip_on=False)
    gax.add_patch(rect)

# Connection lines — thicker
for k, sp in enumerate(zoom_specs):
    gax = grid_axes[sp['i'], sp['j']]
    zax = zoom_axes[k]
    con = ConnectionPatch(
        xyA=(1.0, 0.5), coordsA=gax.transAxes,
        xyB=(0.0, 0.5), coordsB=zax.transAxes,
        color=sp['accent'], linewidth=1.0,
        linestyle=(0, (3, 2)), alpha=0.55,
        arrowstyle='->', mutation_scale=10)
    fig.add_artist(con)

# ============================================================
# Save
# ============================================================
base = str(Path(__file__).resolve().parent / 'assay_readout_dense_grid')
plt.savefig(base + '.svg', bbox_inches='tight', facecolor='white')
plt.savefig(base + '.png', dpi=600, bbox_inches='tight', facecolor='white')
plt.close()
print("Done!")
