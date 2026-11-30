"""
Shared matplotlib style for dopamine paper figures.
Design target: Cell Systems full-width (17.4 cm).
All panels generated at exact publication size — no rescaling in Affinity.

Reference: GRAPHICS_WORKFLOW.md (2026-03-28)
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

# === CANVAS DIMENSIONS (cm) ===
FULL_WIDTH_CM = 17.4       # Cell Systems full width (also fits PNAS 17.8 cm)
HALF_WIDTH_CM = 8.5        # approximate half-width panel
THIRD_WIDTH_CM = 5.5       # approximate third-width panel
GAP_H_CM = 0.5             # horizontal gap between panels
GAP_V_CM = 0.6             # vertical gap between rows
MAX_HEIGHT_CM = 22.5       # PNAS max height

# === FONTS ===
# All text at uniform 7pt — Elowitz lab convention: same size everywhere.
# PNAS minimum is 6pt, so 7pt is safe. If too large, drop all to 6pt together.
FONT_SIZE = 7
FONT_SIZE_TICK = 7
FONT_SIZE_LABEL = 7
FONT_SIZE_TITLE = 7
FONT_FAMILY = 'Arial'

# === COLORS — G-protein families ===
COLOR_GS = '#E8792B'       # orange — Gs family (DRD1, DRD5)
COLOR_GI = '#2E75B6'       # blue — Gi/o family (DRD2, DRD3, DRD4)

# === COLORS — per receptor (inherit from family) ===
COLOR_DRD1 = COLOR_GS
COLOR_DRD2 = COLOR_GI
COLOR_DRD3 = COLOR_GI
COLOR_DRD4 = COLOR_GI
COLOR_DRD5 = COLOR_GS

# Convenience dict for programmatic access
COLOR_BY_RECEPTOR = {
    'DRD1': COLOR_DRD1, 'DRD2': COLOR_DRD2, 'DRD3': COLOR_DRD3,
    'DRD4': COLOR_DRD4, 'DRD5': COLOR_DRD5,
}

# === COLORS — pair functional logic ===
# Purple + gold — colorblind-safe, distinct from all other figure colors:
# orange (Gs), blue (Gi), light-blue (single), dark-green (pair), pink (multi)
COLOR_ANTAGONISTIC = '#7B4FA6'   # purple — antagonistic pairs (Gi+Gs)
COLOR_ADDITIVE = '#DDBB33'       # gold — additive pairs (same G-protein family)

# === COLORS — expression configuration (stacked area / top-10) ===
COLOR_SINGLE = '#A8C8E8'         # light blue
COLOR_PAIR = '#3D7A3D'           # dark green
COLOR_MULTI = '#E8A0B0'          # pink

# === LINE WIDTHS ===
LINE_WIDTH = 0.75          # data lines
LINE_WIDTH_THIN = 0.5      # axes, ticks
LINE_WIDTH_THICK = 1.0     # emphasis lines

# === RECEPTOR ORDERING (Gs-coupled first, then Gi-coupled) ===
DOPAMINE_ORDER = ['DRD1', 'DRD5', 'DRD2', 'DRD3', 'DRD4']
DOPAMINE_ORDER_SHORT = ['D1', 'D5', 'D2', 'D3', 'D4']

def apply_style():
    """Apply publication style to all subsequent matplotlib plots."""
    mpl.rcParams.update({
        # Font
        'font.family': 'sans-serif',
        'font.sans-serif': [FONT_FAMILY, 'Helvetica', 'DejaVu Sans'],
        'font.size': FONT_SIZE,
        'axes.labelsize': FONT_SIZE_LABEL,
        'axes.titlesize': FONT_SIZE_TITLE,
        'xtick.labelsize': FONT_SIZE_TICK,
        'ytick.labelsize': FONT_SIZE_TICK,
        'legend.fontsize': FONT_SIZE_TICK,
        'legend.title_fontsize': FONT_SIZE,

        # Lines and ticks
        'axes.linewidth': LINE_WIDTH_THIN,
        'xtick.major.width': LINE_WIDTH_THIN,
        'ytick.major.width': LINE_WIDTH_THIN,
        'xtick.major.size': 2.5,
        'ytick.major.size': 2.5,
        'lines.linewidth': LINE_WIDTH,

        # SVG: keep text as editable text, not paths
        'svg.fonttype': 'none',
        'pdf.fonttype': 42,

        # Resolution
        'figure.dpi': 150,       # screen preview
        'savefig.dpi': 600,      # export (combination halftone spec)

        # Layout
        'figure.constrained_layout.use': True,
        'axes.spines.top': False,
        'axes.spines.right': False,

        # Legend
        'legend.frameon': False,
        'legend.borderpad': 0.3,
    })

def cm_to_inch(cm):
    """Convert cm to inches for matplotlib figsize."""
    return cm / 2.54

def make_panel(width_cm, height_cm, **subplot_kw):
    """Create a single-axes figure at exact publication size.

    Usage:
        fig, ax = make_panel(5.6, 5.0)
    """
    fig, ax = plt.subplots(
        figsize=(cm_to_inch(width_cm), cm_to_inch(height_cm)),
        **subplot_kw
    )
    return fig, ax

def make_multipanel(width_cm, height_cm, nrows, ncols, **subplot_kw):
    """Create a multi-axes figure at exact publication size.

    Usage:
        fig, axes = make_multipanel(17.4, 5.5, 1, 3)
    """
    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(cm_to_inch(width_cm), cm_to_inch(height_cm)),
        **subplot_kw
    )
    return fig, axes

def save_panel(fig, filename, formats=('svg',)):
    """Save figure in publication format(s).

    Args:
        fig: matplotlib figure
        filename: output path (without extension)
        formats: tuple of formats, e.g. ('svg',) or ('svg', 'pdf', 'png')
    """
    for fmt in formats:
        if fmt == 'svg':
            fig.savefig(f'{filename}.svg', bbox_inches='tight', transparent=False)
        elif fmt == 'tiff':
            fig.savefig(f'{filename}.tiff', bbox_inches='tight', dpi=600,
                        pil_kwargs={'compression': 'tiff_lzw'})
        elif fmt == 'pdf':
            fig.savefig(f'{filename}.pdf', bbox_inches='tight')
        elif fmt == 'png':
            fig.savefig(f'{filename}.png', bbox_inches='tight', dpi=300)
    plt.close(fig)
