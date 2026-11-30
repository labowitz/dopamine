"""Fig 3 — Panel E: model schematic only (Terms list moves to figure caption).

Equations use proper stacked \\frac{} fractions. Title ABOVE the frame.

Output: Fig3_E_model_terms.{svg,png,pdf}
"""
import os
import sys
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, os.path.dirname(__file__))
from _shared_extract import fs  # noqa

fs.apply_style()
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42})

# Narrower canvas (was 7.5 × 6.5 cm); model-only now, so we need just enough
# vertical room for 4 equations with proper stacked fractions.
W_CM, H_CM = 7.0, 3.2
fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))
gs = fig.add_gridspec(1, 1, left=0.02, right=0.98, bottom=0.05, top=0.86)
ax_schema = fig.add_subplot(gs[0, 0])

def add_frame(ax, title):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    frame = FancyBboxPatch(
        (0.01, 0.01), 0.98, 0.97,
        boxstyle="round,pad=0.005,rounding_size=0.020",
        linewidth=0.5, edgecolor='0.5', facecolor='none',
        transform=ax.transAxes, zorder=1,
    )
    ax.add_patch(frame)
    # Title ABOVE the frame
    ax.text(0.02, 1.02, title, fontsize=fs.FONT_SIZE,
            va='bottom', ha='left', color='0.3', style='italic',
            transform=ax.transAxes, zorder=2)

add_frame(ax_schema, 'Model')

# Proper stacked fractions via \dfrac{}. K_m / [G] kept as inline slash
# inside the denominator (avoids nested-fraction visual clutter).
# Compact labels — "Receptor" / "+ Gs, − Gi" detail moves to caption.
schema_eqs = [
    (0.86, '1)', r'$\rho = \rho_0 + (1 - \rho_0) \cdot \dfrac{[L]^n}{[L]^n + K_d^n}$',
        'Occupancy'),
    (0.60, '2)', r'$D = [R] \cdot [G] \cdot \rho$',
        'Signaling Drive'),
    (0.34, '3)', r'$S(D) = \dfrac{D^m}{D^m + K_m^m}$',
        'Transducer Output'),
    (0.10, '4)', r'$y = y_0 \pm A \cdot S$',
        'cAMP Response'),
]
for y, num, eq, lbl in schema_eqs:
    # Equation number on the far left
    ax_schema.text(0.035, y, num, fontsize=fs.FONT_SIZE, va='center', ha='left',
                   color='0.45', transform=ax_schema.transAxes, zorder=3)
    # Equation
    ax_schema.text(0.085, y, eq, fontsize=fs.FONT_SIZE, va='center', ha='left',
                   transform=ax_schema.transAxes, zorder=3)
    # Label on the right
    ax_schema.text(0.96, y, lbl, fontsize=fs.FONT_SIZE - 1.5, color='0.55',
                   va='center', ha='right', transform=ax_schema.transAxes,
                   style='italic', zorder=3)

out = os.path.join(os.path.dirname(__file__), 'Fig3_E_model_terms')
for ext in ('svg', 'png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
print(f'Saved: {out}.{{svg,png,pdf}}')
