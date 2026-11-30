#!/usr/bin/env python3
"""
Figure S5 — AC6 is the sole forskolin-responsive adenylyl cyclase.

Two sub-panels in the Figure 5D style (Gαi-blue background, viridis PE-A binning,
DRD2 dose-response vs a 10 µM forskolin baseline): WT (AC6 present) vs AC6 knockdown
(siAC6 = AC7+AC9 remaining). Plotted on the ABSOLUTE normalized scale
(0 = reporter background, 1 = forskolin ceiling), NOT the per-bin baseline-normalized
scale of Fig 5D and NOT the per-row drift-corrected values — both of those would hide
the flatness. With AC6 knocked down the forskolin-stimulated cAMP never rises: the
response is flat across all dopamine doses and all DRD2 expression bins.

Data: Fig2_6/panel_d_DRD2_doseresponse/data/panel_4b_drd2fsk_raw_v3.npz
      (raw, uncorrected per-(cond,dose,PE-A bin) Cit/KO medians + SEMs).
"""
import os, sys, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.colors as mcolors

SCRIPT_DIR = os.path.abspath(os.path.dirname(__file__))
for _p in [Path(SCRIPT_DIR).resolve(), *Path(SCRIPT_DIR).resolve().parents]:
    if (_p / ".project_root").exists():
        ROOT = _p; break
PANEL_D = ROOT / 'Figure_5' / 'panel_d_DRD2_doseresponse'
sys.path.insert(0, str(PANEL_D / 'src'))
import figure_style as fs
fs.apply_style()
HERE = Path(__file__).resolve().parent

z = np.load(PANEL_D / 'data' / 'panel_4b_drd2fsk_raw_v3.npz')
meta = json.load(open(PANEL_D / 'data' / 'panel_4b_meta_v3.json'))
DENOM = meta['DENOM']; FSK_CEILING = 20.74; BG = FSK_CEILING - DENOM   # reporter background
PEA_MIN = 400.0   # show only real DRD2-expressing bins (matches Fig 5D)

CONDS = [('AC7+AC9 (siAC6)', 'AC6 KD', '(AC7+AC9 remain)')]   # WT shown in main Fig 5D

def fmt_dose(ax, conc):
    real = np.array(sorted(c for c in conc if c > 0)); z0 = real.min() / 10.0
    ax.set_xscale('log')
    ax.set_xticks([z0] + real.tolist())
    ax.set_xticklabels(['0'] + [f'{int(np.floor(np.log10(c)))}' for c in real],
                       fontsize=fs.FONT_SIZE - 1)
    ax.minorticks_off(); ax.set_xlim(z0 * 0.5, real.max() * 3)
    return z0, real

def plot_one(ax, cond, label, sub):
    bg = tuple(0.08 * c + 0.92 for c in mcolors.to_rgb(fs.COLOR_GI))
    ax.set_facecolor(bg)
    raw = z[f'{cond}__raw_medians']; sem = z[f'{cond}__raw_sems']
    mask = z[f'{cond}__mask']; pea = z[f'{cond}__pea_centres']; conc = z[f'{cond}__conc']
    yN = (raw - BG) / DENOM; yE = sem / DENOM
    z0, real = fmt_dose(ax, conc)
    ax.axhline(1.0, color='#666', lw=0.5, ls='--', alpha=0.7, zorder=1)   # FSK ceiling
    keep = np.where(pea >= PEA_MIN)[0]
    norm_color = mcolors.LogNorm(vmin=pea[keep].min(), vmax=pea[keep].max())
    cmap = mpl.colormaps.get_cmap('viridis')
    x = np.where(np.asarray(conc) > 0, np.asarray(conc, float), z0)
    for j in keep:
        good = mask[:, j] & np.isfinite(yN[:, j])
        if good.sum() < 3: continue
        color = cmap(0.4 + 0.55 * norm_color(pea[j]))
        ye = np.where(np.isfinite(yE[:, j]), yE[:, j], 0)
        ax.errorbar(x[good], yN[good, j], yerr=ye[good], fmt='o-', color=color,
                    ms=2.0, mew=0, capsize=0.8, lw=fs.LINE_WIDTH, alpha=0.95, zorder=4)
    ax.set_title(f'{label}\n{sub}', color=fs.COLOR_GI, fontsize=fs.FONT_SIZE,
                 pad=2, linespacing=1.05)

fig, ax = plt.subplots(1, 1, figsize=(fs.cm_to_inch(4.6), fs.cm_to_inch(5.2)))
cond, label, sub = CONDS[0]
plot_one(ax, cond, label, sub)
ax.set_ylim(0, 1.15); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_ylabel('Normalized cAMP\n(fraction of FSK ceiling)', fontsize=fs.FONT_SIZE)
ax.set_xlabel('[DA] (log₁₀ M)', fontsize=fs.FONT_SIZE - 0.5)
fig.tight_layout()

out = HERE / 'SI_AC6_forskolin'
fig.savefig(f'{out}.png', dpi=600, bbox_inches='tight')
fig.savefig(f'{out}.svg', bbox_inches='tight')
# console summary
for cond, label, _ in CONDS:
    raw = z[f'{cond}__raw_medians']; mask = z[f'{cond}__mask']; pea = z[f'{cond}__pea_centres']
    yN = (raw - BG) / DENOM; keep = pea >= PEA_MIN
    avg = np.nanmean(np.where(mask[:, keep], yN[:, keep], np.nan))
    print(f'{label:6s} mean normalized cAMP (high-PE bins): {avg:.2f}')
print('Saved', f'{out}.png')
