#!/usr/bin/env python3
"""
receptor-mediated.

a  dopamine dose-response resolved finely across the bottom of the PE-A axis, six
   independent dates, expressed as fold over each date's own vehicle in the same bin.
b  response at 100 uM dopamine against PE-A bin, for transfected cells and for PE-matched
   genuinely untransfected cells, with the forskolin response of the untransfected cells
   as the positive control.
c  the apparently unlabelled band, PE-A 0-200, with a selective DRD1 antagonist.

ANTAGONIST: R(+)-SCH-23390 hydrochloride (Sigma-Aldrich, D054). Confirmed by Jan 2026-11-03,
matching ACQUISITION_NOTES.txt for Exp_20261013 and the D054-1e-6 / -1e-7 / -1e-8 well names.
Set by the ANTAGONIST constant below; it is the only place the name enters the figure.

Every point is measured. Run after analyze.py:  python3 -I make_untransfected_antagonist_figure.py

"""
import os, glob, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
import numpy as np

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.8,
                     "xtick.major.width": 0.8, "ytick.major.width": 0.8,
                     # keep every label as real text in the vector files, not outlines,
                     # so they stay editable in Affinity Designer / Illustrator
                     "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})

# See the header note: unverified, change here only.
ANTAGONIST = "R(+)-SCH-23390"

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
FINE = [(0, 50), (50, 100), (100, 200), (200, 350), (350, 550), (550, 762), (762, 2718)]
DOSES = np.array([0.0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4])
XVEH = 1e-10
MIN_CELLS = 200
UNTX_DATES = ["20261011", "20261012", "20261013"]
CENTRES = [np.sqrt(max(lo, 25) * hi) for lo, hi in FINE]   # geometric centre, 0-50 -> 25-50

BIN_COL = plt.cm.plasma(np.linspace(0.05, 0.82, len(FINE)))
ANT_COL = {"none": "#111111", "10 nM": "#4575b4", "100 nM": "#f46d43", "1 µM": "#b2182b"}


def Z(tag):
    return np.load(os.path.join(D, tag + ".npz"), allow_pickle=True)


def med(z, lo, hi):
    pe = z["pe"].astype(float)
    m = (pe >= lo) & (pe < hi)
    return float(np.median(z["ratio"][m])) if m.sum() >= MIN_CELLS else np.nan


pub = collections.defaultdict(dict)
for f in glob.glob(os.path.join(D, "pub__*.npz")):
    _, date, dose = os.path.basename(f)[:-4].split("__")
    pub[date][float(dose)] = f
DATES = sorted(pub)

fig = plt.figure(figsize=(7.2, 2.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.0, 1.0], wspace=0.46,
                      left=0.080, right=0.988, top=0.86, bottom=0.215)

# ------------------------------------------------------------------ a
ax = fig.add_subplot(gs[0, 0])
foldA = {}
for bi, (lo, hi) in enumerate(FINE):
    stack = []
    for dt in DATES:
        v = np.array([med(np.load(pub[dt][c], allow_pickle=True), lo, hi) for c in DOSES])
        stack.append(v / v[0])
    A = np.array(stack)
    foldA[(lo, hi)] = A
    mu, se = np.nanmean(A, 0), np.nanstd(A, 0, ddof=1) / np.sqrt(A.shape[0])
    ax.errorbar(np.where(DOSES == 0, XVEH, DOSES), mu, yerr=se, fmt="-o", ms=2.8, lw=1.0,
                elinewidth=0.8, capsize=1.4, color=BIN_COL[bi],
                label=f"{lo:,}–{hi:,}", zorder=3)
ax.axhline(1.0, color="#999999", lw=0.6, ls=":", zorder=0)
ax.set_xscale("log"); ax.set_xlim(4e-11, 3e-4)
ax.set_xticks([XVEH, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4])
ax.set_xticklabels(["veh", "", "$10^{-8}$", "", "$10^{-6}$", "", "$10^{-4}$"])
ax.set_xlabel("dopamine (M)")
ax.set_ylabel("Cit/KO, fold over 0 M dopamine\n(same date, same PE-A bin)", fontsize=7)
ax.set_ylim(0.85, 4.6)
leg = ax.legend(frameon=False, fontsize=5.5, handlelength=1.2, labelspacing=0.18,
                borderpad=0.1, loc="upper left", title="PE-A bin", title_fontsize=5.5)
leg._legend_box.align = "left"
ax.set_title("a", loc="left", fontweight="bold", fontsize=9)
ax.text(0.98, 0.97, "6 dates, mean ± s.e.m.", transform=ax.transAxes, ha="right",
        va="top", fontsize=5.5, color="#444444")

# ------------------------------------------------------------------ b
ax = fig.add_subplot(gs[0, 1])
tx = np.array([foldA[b][:, -1] for b in FINE])                 # (bin, date)
ut_da, ut_fsk = [], []
for lo, hi in FINE:
    d_, f_ = [], []
    for dt in UNTX_DATES:
        for r in (1, 2):
            v = med(Z(f"untx__{dt}__rep{r}__vehicle"), lo, hi)
            d_.append(med(Z(f"untx__{dt}__rep{r}__dopamine_1e-4"), lo, hi) / v)
            f_.append(med(Z(f"untx__{dt}__rep{r}__forskolin_1e-5"), lo, hi) / v)
    ut_da.append(d_); ut_fsk.append(f_)
ut_da, ut_fsk = np.array(ut_da), np.array(ut_fsk)

for y, col, lab, mk in [(tx, "#b2182b", "transfected", "o"),
                        (ut_da, "#2166ac", "untransfected", "s"),
                        (ut_fsk, "#777777", "untransfected + 10 µM FSK", "^")]:
    for bi, c in enumerate(CENTRES):
        ax.plot([c] * y.shape[1], y[bi], mk, ms=2.4, mfc="none", mec=col, mew=0.7,
                alpha=0.55, zorder=2)
    ax.plot(CENTRES, np.nanmean(y, 1), "-" + mk, ms=4, lw=1.2, color=col, mfc="white",
            mew=1.1, label=lab, zorder=4)
ax.axhline(1.0, color="#999999", lw=0.6, ls=":", zorder=0)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("surface DRD1, PE-A")
ax.set_ylabel("Cit/KO at 100 µM dopamine,\nfold over 0 M dopamine", fontsize=7)
ax.yaxis.set_major_locator(FixedLocator([1, 2, 3, 5, 10]))
ax.yaxis.set_major_formatter(FixedFormatter(["1", "2", "3", "5", "10"]))
ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_ylim(0.82, 16)
ax.legend(frameon=False, fontsize=5.5, handlelength=1.2, labelspacing=0.3, borderpad=0.1,
          loc="upper left", ncol=1)
ax.set_title("b", loc="left", fontweight="bold", fontsize=9)

# ------------------------------------------------------------------ c
ax = fig.add_subplot(gs[0, 2])
LO, HI = 0, 200
arms = [("none", None), ("10 nM", "SCH_1e-8"), ("100 nM", "SCH_1e-7"), ("1 µM", "SCH_1e-6")]
for label, key in arms:
    if key is None:
        per = np.array([[med(Z(f"ant__SCH_0__rep{r}__{c:g}"), LO, HI) for c in DOSES]
                        for r in (1, 2, 3)])
        per = per / per[:, :1]
        y, e = per.mean(0), per.std(0, ddof=1) / np.sqrt(3)
    else:
        v = np.array([med(Z(f"ant__{key}__{c:g}"), LO, HI) for c in DOSES])
        y, e = v / v[0], None
    ax.errorbar(np.where(DOSES == 0, XVEH, DOSES), y, yerr=e, fmt="-o", ms=3.0, lw=1.1,
                elinewidth=0.8, capsize=1.4, color=ANT_COL[label], label=label, zorder=3)
ax.axhline(1.0, color="#999999", lw=0.6, ls=":", zorder=0)
ax.set_xscale("log"); ax.set_xlim(4e-11, 3e-4)
ax.set_xticks([XVEH, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4])
ax.set_xticklabels(["veh", "", "$10^{-8}$", "", "$10^{-6}$", "", "$10^{-4}$"])
ax.set_xlabel("dopamine (M)")
ax.set_ylabel("Cit/KO, fold over 0 M dopamine\n(same antagonist concentration)", fontsize=7)
ax.set_ylim(0.9, 1.45)
ax.legend(frameon=False, fontsize=5.5, handlelength=1.2, labelspacing=0.22, borderpad=0.1,
          loc="upper left", title=f"{ANTAGONIST}   (PE-A 0–200)", title_fontsize=5.5)
ax.set_title("c", loc="left", fontweight="bold", fontsize=9)
ax.text(0.98, 0.04, "each curve divided by its own\n0 M dopamine well",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=5.5, color="#444444",
        linespacing=1.5)

out = os.path.join(HERE, "figures", "untransfected_and_antagonist")
fig.savefig(out + ".png", dpi=400)
fig.savefig(out + ".pdf")
fig.savefig(out + ".svg")
print("wrote figures/untransfected_and_antagonist .png .pdf .svg")
print(f"\npanel b, transfected fold at 100 uM:   " +
      "  ".join(f"{np.nanmean(tx[i]):.2f}" for i in range(len(FINE))))
print(f"panel b, untransfected fold at 100 uM: " +
      "  ".join(f"{np.nanmean(ut_da[i]):.2f}" for i in range(len(FINE))))
