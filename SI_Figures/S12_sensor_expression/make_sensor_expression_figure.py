#!/usr/bin/env python3
"""
ONE PANEL.

The index-validation panel
half the figure. Its numbers survive in results/panelA_k_per_date.csv, which this script still
writes, and the legend states the fit quality in one clause.

Panels C and D of the original figure remain dropped. Those stratified cells by sensor-abundance
FL1/FL7 and the stratification variable is built from FL7, so the top quartile carries a larger
denominator than the bottom. See README, "What does NOT stand: Panels C and D".

WHAT THE PANEL SHOWS. Every curve is a fold change, each normalised to its own lowest-receptor
bin, so all of them share one y-axis and can be read against each other. That shared scale is the
entire argument: across the same ~400-fold span of surface DRD1, sensor concentration moves a few
percent while the cAMP response moves about threefold. If sensor abundance drove the potency
shift, the blue curve would have to climb like the orange one. It does not.

  blue    sensor concentration, E / FSC-A^1.5, where E = FL1 + k*FL7 is total sensor and the
          1.5 power converts a whole-cell amount to a concentration (the empirical slope of
          log sensor against log FSC is 1.39)
  orange  cAMP response at saturating dopamine, raw Citrine/KO525, from the same wells
  grey    the same sensor amount under two weaker normalisations, total E and E / FSC-A, shown
          so the claim does not rest on the choice of exponent

Two independent batches are drawn alike, so each quantity appears as two lines.

Layout: 11.4 cm wide, PNG + SVG + PDF.
Run from this folder:  python3 -I make_sensor_expression_figure.py

"""
import collections
import csv
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

os.chdir(os.path.dirname(os.path.abspath(__file__)))
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7,
                     'axes.linewidth': 0.8, 'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'svg.fonttype': 'none'})
CM = 1 / 2.54
D = "data"


def load(batch):
    rec = collections.defaultdict(list)
    for f in sorted(glob.glob(f"{D}/{batch}__*.npz")):
        z = np.load(f, allow_pickle=True)
        rec[(str(z['date']), float(z['dose']))].append(
            dict(fl1=z['fl1'].astype(float), fl7=z['fl7'].astype(float),
                 pe=z['pe'].astype(float), fsc=z['fsc'].astype(float)))
    return rec


def fit_k(rec, date=None):
    """Weight k in E = FL1 + k*FL7, from the negative slope of per-well FL1 against FL7."""
    m1, m7 = [], []
    for (d, dose), ws in rec.items():
        if date and d != date:
            continue
        for w in ws:
            m1.append(np.median(w['fl1'])); m7.append(np.median(w['fl7']))
    m1, m7 = np.array(m1), np.array(m7)
    sl, ic = np.polyfit(m7, m1, 1)
    r2 = 1 - np.sum((m1 - (sl * m7 + ic)) ** 2) / np.sum((m1 - m1.mean()) ** 2)
    return -sl, r2, m7, m1


pub, new_ = load("published"), load("newbatch")

# per-date index fits: no longer plotted, still deposited and quoted in the legend
rows_a = []
for dt in sorted({d for d, _ in pub}):
    k, r2, x, _ = fit_k(pub, dt)
    rows_a.append([dt, f"{k:.2f}", f"{r2:.4f}", len(x)])
R2S = [float(r[2]) for r in rows_a]
KS = [float(r[1]) for r in rows_a]

fig = plt.figure(figsize=(11.4 * CM, 6.6 * CM))
ax = fig.add_axes([0.125, 0.165, 0.855, 0.75])

COL = {'aux': '0.74', 'conc': '#2E75B6', 'camp': '#E8792B'}
rows_b, span = [], {}
for bi, (lab, rec, mk) in enumerate([("published", pub, 'o'), ("new batch", new_, 's')]):
    k, _, _, _ = fit_k(rec)
    PE = np.concatenate([w['pe'] for ws in rec.values() for w in ws])
    E = np.concatenate([w['fl1'] + k * w['fl7'] for ws in rec.values() for w in ws])
    FS = np.concatenate([w['fsc'] for ws in rec.values() for w in ws])
    # saturating-dopamine cAMP, from the same wells: the quantity the control has to beat
    dmax = max(d for _, d in rec)
    satw = [w for (dt, d), ws in rec.items() if d == dmax for w in ws]
    PEs = np.concatenate([w['pe'] for w in satw])
    RAT = np.concatenate([w['fl1'] / w['fl7'] for w in satw])

    ed = np.percentile(PE[PE > 0], [1, 15, 30, 45, 60, 75, 90, 99.5])
    xs, raw, c1, c15, cam, xc = [], [], [], [], [], []
    for i in range(len(ed) - 1):
        m = (PE >= ed[i]) & (PE < ed[i + 1])
        if m.sum() >= 500:
            xs.append(np.median(PE[m])); raw.append(np.median(E[m]))
            c1.append(np.median(E[m] / FS[m])); c15.append(np.median(E[m] / FS[m] ** 1.5))
        ms = (PEs >= ed[i]) & (PEs < ed[i + 1])
        if ms.sum() >= 200:
            xc.append(np.median(PEs[ms])); cam.append(np.median(RAT[ms]))
    raw = np.array(raw) / raw[0]; c1 = np.array(c1) / c1[0]; c15 = np.array(c15) / c15[0]
    cam = np.array(cam) / cam[0]
    span[lab] = (xs[-1] / xs[0], c15.max(), cam.max())

    for y in (raw, c1):
        ax.plot(xs, y, color=COL['aux'], ls='-', lw=0.8, marker=mk, ms=2.0, zorder=2)
    ax.plot(xs, c15, color=COL['conc'], ls='-', lw=1.8, marker=mk, ms=3.6, zorder=4)
    ax.plot(xc, cam, color=COL['camp'], ls='-', lw=1.8, marker=mk, ms=3.6, zorder=5)
    print(f"  {lab}: sensor conc. {c15.min():.2f} to {c15.max():.2f}, "
          f"cAMP {cam.min():.2f} to {cam.max():.2f}")
    for x, a, b, c in zip(xs, raw, c1, c15):
        rows_b.append([lab, f"{x:.0f}", f"{a:.3f}", f"{b:.3f}", f"{c:.3f}"])

ax.axhline(1.0, color='k', lw=0.7, ls=':', zorder=1)
ax.set_xscale('log')
ax.set_xlabel('Surface DRD1 (PE-A, a.u.)')
ax.set_ylabel('Fold change across the DRD1 range\n(each curve relative to its own lowest bin)')
ax.set_ylim(0.85, 3.6)
ax.legend(handles=[
    Line2D([], [], color=COL['camp'], lw=1.8, marker='o', ms=3.6,
           label='cAMP response at saturating dopamine'),
    Line2D([], [], color=COL['conc'], lw=1.8, marker='o', ms=3.6,
           label='sensor concentration,  E / FSC-A$^{1.5}$'),
    Line2D([], [], color=COL['aux'], lw=0.8, marker='o', ms=2.0,
           label='sensor, other normalizations (E,  E / FSC-A)')],
    frameon=False, fontsize=6.0, loc='upper left', handlelength=1.6,
    labelspacing=0.3, borderpad=0.1)
ax.text(0.985, 0.30, 'two independent batches,\neach drawn separately',
        transform=ax.transAxes, ha='right', va='top', fontsize=5.8,
        color='0.35', linespacing=1.3)
for s in ('right', 'top'):
    ax.spines[s].set_visible(False)

os.makedirs("figures", exist_ok=True)
os.makedirs("results", exist_ok=True)
stem = "figures/sensor_expression"
for ext in ("png", "svg", "pdf"):
    fig.savefig(f"{stem}.{ext}", dpi=600 if ext == "png" else None,
                bbox_inches="tight", facecolor="white")
print(f"wrote {stem}.{{png,svg,pdf}}")
with open("results/panelA_k_per_date.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["date", "k", "R2", "n_wells"]); w.writerows(rows_a)
with open("results/panelB_sensor_vs_receptor.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["batch", "median_PE", "E_rel", "E_FSC_rel", "E_FSC15_rel"]); w.writerows(rows_b)
print(f"   index fits: k {min(KS):.1f} to {max(KS):.1f}, R2 {min(R2S):.3f} to {max(R2S):.3f}")
for lab, (sp, mx, cm) in span.items():
    print(f"   {lab:<10} receptor span {sp:,.0f}-fold   max volume-normalised sensor "
          f"{100 * (mx - 1):.0f}% above the lowest bin")
