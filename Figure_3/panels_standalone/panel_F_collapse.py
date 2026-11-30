"""Fig 3 — Panel F: master-curve collapse.

All three conditions (WT, ΔGₛ 1 nM, ΔGₛ 33 nM) on a single S(D) master curve.
WT uses viridis to match Panel A/B/C/D. Colorbars sit inside the canvas bounds.

Output: Fig3_F_collapse.{svg,png,pdf}
"""
import os
import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colorbar import ColorbarBase
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(__file__))
from _shared_extract import (  # noqa
    extract_perturbation, load_signas_params, fs, dm,
)

df, df_si, df_005, keep_bins = extract_perturbation()
p, sig33, sig1nM = load_signas_params()
G_fit, A_eff = sig33['G_fit'], sig33['A_eff']
G_fit_1nM, A_eff_1nM = sig1nM['G_fit'], sig1nM['A_eff']

fs.apply_style()
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42})

all_pea = sorted(set(df['expr_center'].tolist() +
                     df_si['expr_center'].tolist() +
                     df_005['expr_center'].tolist()))
norm_color = mcolors.LogNorm(vmin=max(min(all_pea), 100), vmax=max(all_pea))
cmap_wt = mpl.colormaps.get_cmap('viridis')
cmap_kd_1nM = mpl.colormaps.get_cmap('Purples')
cmap_kd_33nM = mpl.colormaps.get_cmap('YlGnBu')

def kd_color(cmap, pea, lo=0.25, hi=0.85):
    t = norm_color(pea)
    return cmap(lo + t * (hi - lo))

_alpha = 0.08
BG_GS = tuple(_alpha * c + (1 - _alpha) for c in mpl.colors.to_rgb(fs.COLOR_GS))

bins_sorted = sorted(df['bin_id'].unique())
collapse_bins = bins_sorted[2:]
rho0 = p.get('rho0', 0.0)
m_val = p.get('m', 1.0)

D_all = []
for bid in bins_sorted:
    sub = df[(df['bin_id'] == bid) & (df['conc'] > 0)]
    if sub.empty: continue
    tau = sub['expr_median'].iloc[0]
    rho = rho0 + (1 - rho0) * sub['conc'].values**p['n'] / (p['Kd']**p['n'] + sub['conc'].values**p['n'])
    D_all.extend((tau * rho).tolist())
for df_pert, G_val in [(df_si, G_fit), (df_005, G_fit_1nM)]:
    for bid in sorted(df_pert['bin_id'].unique()):
        sub = df_pert[(df_pert['bin_id'] == bid) & (df_pert['conc'] > 0)]
        if sub.empty: continue
        occ = sub['conc'].values**p['n'] / (p['Kd']**p['n'] + sub['conc'].values**p['n'])
        rho_s = rho0 + (1 - rho0) * occ
        D_all.extend((sub['expr_median'].iloc[0] * G_val * rho_s).tolist())
D_lo, D_hi = max(min(D_all) / 2, 1e-1), max(D_all) * 2

# ─── Figure: no colorbars (moved to Panel C+D), wider plot area ──────
W_CM, H_CM = 6.9, 4.6
fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))
gs = fig.add_gridspec(1, 1, left=0.13, right=0.97, bottom=0.22, top=0.92)
ax = fig.add_subplot(gs[0, 0])
ax.set_facecolor(BG_GS)

D_fine = np.logspace(np.log10(D_lo), np.log10(D_hi), 300)
S_fine = D_fine**m_val / (D_fine**m_val + p['Km']**m_val)
ax.plot(D_fine, S_fine, 'k-', lw=fs.LINE_WIDTH_THICK, zorder=1)

def add_points(df_in, G_val, A_eff_val, cmap_in, marker, is_wt=False):
    for bid in sorted(df_in['bin_id'].unique()):
        if bid not in collapse_bins: continue
        sub = df_in[df_in['bin_id'] == bid].sort_values('conc')
        sub_nz = sub[sub['conc'] > 0]
        if sub_nz.empty: continue
        tau = sub_nz['expr_median'].iloc[0]
        center = sub_nz['expr_center'].iloc[0]
        if is_wt:
            color = cmap_wt(norm_color(center))
        else:
            color = kd_color(cmap_in, center)
        concs = sub_nz['conc'].values
        rho = rho0 + (1 - rho0) * concs**p['n'] / (p['Kd']**p['n'] + concs**p['n'])
        D_b = tau * (1.0 if is_wt else G_val) * rho
        y_obs = sub_nz['response_mean'].values
        yerr = sub_nz['response_sem'].values
        if is_wt:
            s = (y_obs - p['y0']) / p['A']
            serr = yerr / p['A']
        else:
            s = y_obs / A_eff_val
            serr = yerr / A_eff_val
        ax.errorbar(D_b, s, yerr=serr, fmt=marker, color=color,
                    ms=2.5 if is_wt else 3.0, capsize=1.0, lw=0.5,
                    alpha=0.9, zorder=5 if is_wt else 6)

add_points(df, 1.0, None, cmap_wt, 'o', is_wt=True)
add_points(df_005, G_fit_1nM, A_eff_1nM, cmap_kd_1nM, 's')
add_points(df_si, G_fit, A_eff, cmap_kd_33nM, '^')

ax.set_xscale('log')
ax.set_xlim(2, D_hi)
ax.set_ylim(-0.05, 1.05)
ax.set_xlabel('D = [R]·[Gₛ]·ρ')
ax.set_ylabel('S (signal fraction)')
ax.set_title('Curve collapse', fontsize=fs.FONT_SIZE, pad=2)

# Marker legend: WT (●), 1 nM (■), 33 nM (▲). Top-left of the panel.
_mid_pea = (norm_color.vmin * norm_color.vmax) ** 0.5
legend_handles = [
    Line2D([0], [0], marker='o', color=cmap_wt(norm_color(_mid_pea)),
           ls='', ms=4, label='WT'),
    Line2D([0], [0], marker='s', color=kd_color(cmap_kd_1nM, _mid_pea),
           ls='', ms=4, label='ΔGₛ 1 nM'),
    Line2D([0], [0], marker='^', color=kd_color(cmap_kd_33nM, _mid_pea),
           ls='', ms=4, label='ΔGₛ 33 nM'),
]
ax.legend(handles=legend_handles, fontsize=fs.FONT_SIZE - 1.5,
          loc='upper left', frameon=False,
          handletextpad=0.3, borderpad=0.2, labelspacing=0.25)

# Colorbars moved to Panel C+D (shared between perturbation curves and
# their collapse). Just the legend remains here to disambiguate glyphs.

out = os.path.join(os.path.dirname(__file__), 'Fig3_F_collapse')
for ext in ('svg', 'png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
print(f'Saved: {out}.{{svg,png,pdf}}')
