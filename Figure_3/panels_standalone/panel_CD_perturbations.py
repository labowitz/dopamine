"""Fig 3 — Panel C (ΔGₛ 1 nM siRNA) + Panel D (ΔGₛ 33 nM siRNA).

WT curves in viridis (matches Panel A/B/F). NO colorbar — shared with Panel F.

Output: Fig3_CD_perturbations.{svg,png,pdf}
"""
import os
import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colorbar import ColorbarBase

sys.path.insert(0, os.path.dirname(__file__))
from _shared_extract import (  # noqa
    extract_perturbation, load_signas_params, fs, dm,
)

df, df_si, df_005, keep_bins = extract_perturbation()
p, sig33, sig1nM = load_signas_params()
G_fit, A_eff, Km_eff = sig33['G_fit'], sig33['A_eff'], sig33['Km_eff']
G_fit_1nM, A_eff_1nM, Km_eff_1nM = sig1nM['G_fit'], sig1nM['A_eff'], sig1nM['Km_eff']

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

# Match A+B dimensions (10 × 4 cm) — three colorbars on the right
# carry the WT/ΔGₛ 1 nM/ΔGₛ 33 nM legends moved here from Panel F.
W_CM, H_CM = 10.0, 4.0
fig = plt.figure(figsize=(fs.cm_to_inch(W_CM), fs.cm_to_inch(H_CM)))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.06], wspace=0.10,
                      left=0.12, right=0.88, bottom=0.28, top=0.85)
ax_1nM = fig.add_subplot(gs[0, 0])
ax_33 = fig.add_subplot(gs[0, 1], sharey=ax_1nM)
# Three stacked colorbars in the third column (WT / 1 nM / 33 nM)
gs_cbs = gs[0, 2].subgridspec(3, 1, hspace=0.4)
ax_cb_wt = fig.add_subplot(gs_cbs[0, 0])
ax_cb_1nM = fig.add_subplot(gs_cbs[1, 0])
ax_cb_33 = fig.add_subplot(gs_cbs[2, 0])

for ax in (ax_1nM, ax_33):
    ax.set_facecolor(BG_GS)

bins_sorted = sorted(df['bin_id'].unique())
conc_vals = np.sort(df['conc'].unique())
real_concs = conc_vals[conc_vals > 0]
zero_pos = real_concs.min() / 10.0
conc_fine = np.logspace(np.log10(real_concs.min()) - 0.3,
                        np.log10(real_concs.max()) + 0.15, 200)
Gpool = p.get('Gpool', 1.0)
rho0 = p.get('rho0', 0.0)
m_val = p.get('m', 1.0)

def get_wt_show_bins(df_kd):
    kd_max = df_kd['response_mean'].max() if not df_kd.empty else 0.5
    show = set()
    for bid in bins_sorted:
        sub = df[df['bin_id'] == bid]
        if sub.empty:
            continue
        wt_max = sub.loc[sub['conc'] == sub['conc'].max(), 'response_mean'].values
        if len(wt_max) > 0 and wt_max[0] > kd_max + 0.02:
            show.add(bid)
    show.update(bins_sorted[-2:])
    return show

def plot_wt(ax, show_bins):
    for bid in bins_sorted:
        sub = df[df['bin_id'] == bid].sort_values('conc')
        if sub.empty or bid not in show_bins:
            continue
        center = sub['expr_center'].iloc[0]
        tau = sub['expr_median'].iloc[0]
        color = cmap_wt(norm_color(center))
        x = np.where(sub['conc'] > 0, sub['conc'], zero_pos)
        ax.errorbar(x, sub['response_mean'], yerr=sub['response_sem'],
                    fmt='o', color=color, ms=2.0, capsize=1.0, lw=0.5,
                    alpha=0.85, zorder=5)
        y_curve = dm.operational_model(conc_fine, tau,
            Kd=p['Kd'], n=p['n'], Km=p['Km'], A=p['A'], y0=p['y0'],
            Gpool=Gpool, rho0=rho0, m=m_val)
        y_zero = float(dm.operational_model(0.0, tau,
            Kd=p['Kd'], n=p['n'], Km=p['Km'], A=p['A'], y0=p['y0'],
            Gpool=Gpool, rho0=rho0, m=m_val))
        ax.plot(np.concatenate([[zero_pos], conc_fine]),
                np.concatenate([[y_zero], y_curve]),
                '-', color=color, lw=fs.LINE_WIDTH, alpha=0.85, zorder=3)

def plot_kd(ax, df_kd, G_kd, A_eff_k, Km_eff_k, cmap_kd, marker):
    for bid in sorted(df_kd['bin_id'].unique()):
        sub = df_kd[df_kd['bin_id'] == bid].sort_values('conc')
        if sub.empty:
            continue
        center = sub['expr_center'].iloc[0]
        tau = sub['expr_median'].iloc[0]
        color = kd_color(cmap_kd, center)
        x = np.where(sub['conc'] > 0, sub['conc'], zero_pos)
        ax.errorbar(x, sub['response_mean'], yerr=sub['response_sem'],
                    fmt=marker, color=color, ms=2.5, capsize=1.0, lw=0.5,
                    alpha=0.9, zorder=6)
        y_curve = dm.operational_model(conc_fine, tau,
            Kd=p['Kd'], n=p['n'], Km=Km_eff_k, A=A_eff_k, y0=0.0,
            Gpool=1.0, rho0=rho0, m=m_val)
        y_zero = float(dm.operational_model(0.0, tau,
            Kd=p['Kd'], n=p['n'], Km=Km_eff_k, A=A_eff_k, y0=0.0,
            Gpool=1.0, rho0=rho0, m=m_val))
        ax.plot(np.concatenate([[zero_pos], conc_fine]),
                np.concatenate([[y_zero], y_curve]),
                '--', color=color, lw=fs.LINE_WIDTH, alpha=0.85, zorder=4)

plot_wt(ax_1nM, get_wt_show_bins(df_005))
plot_kd(ax_1nM, df_005, G_fit_1nM, A_eff_1nM, Km_eff_1nM, cmap_kd_1nM, 's')
plot_wt(ax_33, get_wt_show_bins(df_si))
plot_kd(ax_33, df_si, G_fit, A_eff, Km_eff, cmap_kd_33nM, '^')

for ax, ttl in [(ax_1nM, 'ΔGₛ (1 nM siRNA)'), (ax_33, 'ΔGₛ (33 nM siRNA)')]:
    ax.set_xscale('log')
    ax.set_xticks([zero_pos] + list(real_concs))
    ax.set_xticklabels(['0'] + [str(int(np.floor(np.log10(c)))) for c in real_concs])
    ax.minorticks_off()
    ax.set_xlim(zero_pos * 0.6, real_concs.max() * 1.5)
    ax.set_ylim(0, 1.0)
    ax.set_title(ttl, fontsize=fs.FONT_SIZE)
    ax.set_xlabel('[DA] (log₁₀ M)')

ax_1nM.set_ylabel('Normalized signal')
plt.setp(ax_33.get_yticklabels(), visible=False)

def _trunc(cmap, lo=0.25, hi=0.85, n=256):
    return mcolors.LinearSegmentedColormap.from_list(
        'trunc', cmap(np.linspace(lo, hi, n)), N=n)

# Three colorbars (WT viridis, 1 nM purple, 33 nM blue)
for ax_cb, cmap_ in [(ax_cb_wt, cmap_wt),
                     (ax_cb_1nM, _trunc(cmap_kd_1nM)),
                     (ax_cb_33, _trunc(cmap_kd_33nM))]:
    ColorbarBase(ax_cb, cmap=cmap_, norm=norm_color, orientation='vertical')
    ax_cb.tick_params(labelsize=3.5)
# Single shared label on the middle (1 nM) colorbar
ax_cb_1nM.set_ylabel('Receptor expression (a.u.)',
                     fontsize=fs.FONT_SIZE, labelpad=4)

out = os.path.join(os.path.dirname(__file__), 'Fig3_CD_perturbations')
for ext in ('svg', 'png', 'pdf'):
    fig.savefig(f'{out}.{ext}', dpi=600)
print(f'Saved: {out}.{{svg,png,pdf}}')
