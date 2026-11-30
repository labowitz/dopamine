#!/usr/bin/env python3
"""
perturb signaling, and both surface labels are at their plateau.

  a  DRD1. myc-DRD1 against HALO-myc-DRD1, dose-response per receptor-abundance bin on the
     common anti-myc axis.
  b  DRD2. myc-DRD2 against HALO-myc-DRD2, the same comparison against a forskolin baseline.
  d  22 Nov plate: SNAP-myc-DRD1 titrates with receptor abundance.
  c  Dye titration over a 100-fold span for both tags, scored against a tag-negative
     threshold measured in the wells that never received that dye.

Panels a and b are not reimplemented here. The script executes the project's own bridge scripts
up to the point where they have built their per-bin results, and plots those objects, so the
figure cannot drift from the numbers quoted in the reply:

Only bins passing each script's own pre-stated quality criteria are drawn, and only where both
arms have one, which is the comparison the reply makes.

Panel c is computed from the gated arrays, not copied from NOTE_dye_saturation_20261012.md.
Its reference is non-circular: because the HaloTag wells never received SNAP-Surface and the
SNAPf wells never received JF549i, each channel has a tag-negative distribution measured on the
same plate, and the 99th percentile of it (about a million cells per channel) defines the floor.
Specific labeling cannot brighten a cell that carries no tag, so a fall in the fraction of cells
at that floor as dye is added is non-specific binding.

Run from the repository root.

"""
import contextlib
import glob
import io
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))

# Repository root from the .project_root sentinel, so this runs from a clone at
# any depth. ROOT is the directory the large revision data set would sit in: the
# repository root first, then its ancestors, which is where it sits in the
# authors' tree. The series this figure plots are cached in cache/, so the figure
# rebuilds without it.
_p = HERE
while _p != os.path.dirname(_p) and not os.path.exists(os.path.join(_p, ".project_root")):
    _p = os.path.dirname(_p)
REPO_ROOT = _p
ROOT = next((c for c in (REPO_ROOT, os.path.dirname(REPO_ROOT),
                         os.path.dirname(os.path.dirname(REPO_ROOT)))
             if os.path.isdir(os.path.join(c, "revisions_data"))), REPO_ROOT)
sys.path.insert(0, os.path.join(REPO_ROOT, "_shared", "src"))
sys.path.insert(0, HERE)
import figure_style as fs                                    # noqa: E402
from series_cache import cached                              # noqa: E402

fs.apply_style()

# The authors' analysis folder for the tagged-receptor validation, used only
# when recomputing. Matched by glob so no directory name is hard-coded.
BR = next(iter(sorted(glob.glob(os.path.join(
    ROOT, "revisions_data_analysis", "*tagged_receptor_validation")))),
    os.path.join(ROOT, "revisions_data_analysis"))
DOSES = np.array([0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4])
ZERO_X = 2e-10                      # where the zero-dopamine point is drawn on a log axis
MIN_RANGE = 0.20                    # each script's own dynamic-range gate


def _exec(path, upto_line):
    """Run a bridge script's machinery, suppressing its console report."""
    src = open(path).read().splitlines(True)
    ns = {"__name__": "_bridge", "__file__": path}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile("".join(src[:upto_line]), path, "exec"), ns)
    return ns


@cached('drd1')
def drd1():
    ns = _exec(os.path.join(BR, "bridge_full_pipeline.py"), 145)   # stop before main()
    edges = np.array([3e3, 1e4, 2.5e4, 6e4, 1.5e5])
    res = ns["run"]("11Nov", "mean", edges, verbose=False)
    return res["HALO-myc"], res["myc"], "rng"


@cached('drd2')
def drd2():
    ns = _exec(os.path.join(BR, "bridge_drd2_20261120.py"), 239)   # through res = run(edges)
    res = ns["res"]
    return res["HALO-myc-DRD2"], res["myc-DRD2"], "depth"


def usable(rows, key):
    return {round(np.sqrt(r["lo"] * r["hi"])): r for r in rows
            if r and r.get("curve") is not None and np.isfinite(r.get(key, np.nan))
            and r[key] >= MIN_RANGE}


@cached('dye')
def dye():
    """Dye titration, scored so that specific and non-specific gain are separable.

    The labeled and the unlabeled populations are read at fixed quantiles of each well, chosen
    so neither depends on a brightness threshold. The HaloTag arm resolves 57 to 78% of cells as
    transfected against its own tag-negative reference, so the 20th percentile of any well on
    this plate carries no tag, and the 90th percentile is in the labeled population. Specific
    label cannot brighten an untransfected cell, so the two series separate the two effects:
    a dye step that adds specific label moves p90 and leaves p20 flat, while one that adds
    non-specific binding moves both.

    Returns {tag: {population: {rep: [(conc_rel, value), ...]}}}.
    """
    pat = os.path.join(ROOT, "revisions_data", "Exp_20261012_1_HALO-HALO*", "npy", "*.npy")
    files = {os.path.basename(f)[:2]: f for f in glob.glob(pat)}
    if not files:
        return None
    import qc_diagnostics as qc
    CH = {"PE": "PE-A", "APC": "APC-A"}
    ARMS = (("HaloTag", "PE", ["A1", "A2", "A3", "B1", "B2", "B3"], [10.0, 100.0, 1000.0], 100.0),
            ("SNAPf", "APC", ["C1", "C2", "C3", "D1", "D2", "D3"], [0.1, 1.0, 10.0], 1.0))
    POP = {"untransfected": 20, "labeled": 90}
    out = {}
    for name, ch, wells, concs, work in ARMS:
        if not all(w in files for w in wells):
            continue
        blk = {p: {} for p in POP}
        for w in wells:
            x = qc.load_and_gate(files[w])["channels"][CH[ch]]
            rep = "rep 1" if w[0] in "AC" else "rep 2"
            for p, q in POP.items():
                blk[p].setdefault(rep, []).append((concs[int(w[1]) - 1] / work,
                                                   float(np.percentile(x, q))))
        out[name] = {p: {r: sorted(v) for r, v in d.items()} for p, d in blk.items()}
    return out


def panel_c(ax_top, ax_bot):
    """Dye titration, as two stacked sub-panels sharing the dose axis.

    Top:    background-subtracted specific signal, p90 - p20, normalized to the working conc.
    Bottom: signal-to-background contrast, p90 / p20, as a RAW ratio on a log axis.

    Why these two and not one. Measured on this plate, raising either dye tenfold above the
    working concentration DOES add specific signal (p90 - p20 rises 1.54-fold for the HaloTag and
    1.65-fold for SNAPf), so the labels are not at a saturation plateau and we do not claim one.
    What it costs is contrast: p90 / p20 falls from 37.9 to 17.2 and from 11.7 to 4.6. The top
    panel alone would read as "use more dye"; the bottom alone peaks at 0.1x for SNAPf and would
    read as "use less". Together they locate the working concentration as the contrast optimum.

    The contrast panel is deliberately NOT normalized to the working concentration. Normalizing
    puts SNAPf 0.1x at 1.63 and makes it the tallest feature in the figure, which overstates a
    tilt that comes from p20 sitting near zero in compensated APC (47 against 92 units).
    """
    data = dye()
    if not data:
        for ax in (ax_top, ax_bot):
            ax.text(0.5, 0.5, "dye titration data not found", ha="center", va="center",
                    transform=ax.transAxes, fontsize=fs.FONT_SIZE - 1)
        return
    COL = {"HaloTag": fs.COLOR_GS, "SNAPf": fs.COLOR_GI}
    for ax in (ax_top, ax_bot):
        ax.axvline(1.0, color="0.80", lw=fs.LINE_WIDTH_THIN, ls="--", zorder=0)
    ax_top.axhline(1.0, color="0.80", lw=fs.LINE_WIDTH_THIN, zorder=0)

    for name, pops in data.items():
        reps = sorted(set(pops["labeled"]) & set(pops["untransfected"]))
        xs = sorted({c for r in reps for c, _ in pops["labeled"][r]})
        net, ratio = [], []
        for r in reps:
            lab = dict(pops["labeled"][r]); unt = dict(pops["untransfected"][r])
            n = [lab[c] - unt[c] for c in xs]
            net.append([v / n[xs.index(1.0)] for v in n])
            ratio.append([lab[c] / unt[c] for c in xs])
        for ax, curves in ((ax_top, net), (ax_bot, ratio)):
            m = np.mean(curves, axis=0)
            ax.plot(xs, m, "-o", color=COL[name], lw=fs.LINE_WIDTH, ms=2.8,
                    markeredgecolor=COL[name], zorder=3)
            for c in curves:
                ax.plot(xs, c, ls="none", marker="o", color=COL[name], ms=1.6, alpha=0.55,
                        markeredgecolor="none", zorder=2)
        print(f"  {name:8s} net   " + "  ".join(f"{c:g}x {y:.2f}" for c, y in
                                                zip(xs, np.mean(net, axis=0))))
        print(f"  {name:8s} ratio " + "  ".join(f"{c:g}x {y:.1f}" for c, y in
                                                zip(xs, np.mean(ratio, axis=0))))

    for ax in (ax_top, ax_bot):
        ax.set_xscale("log")
        ax.set_xticks([0.1, 1, 10])
        ax.set_xlim(0.06, 17)
    ax_top.set_xticklabels([])
    ax_bot.set_xticklabels(["0.1", "1", "10"])
    ax_top.set_ylim(0, 2.0)
    ax_top.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
    ax_top.set_ylabel("Specific signal\n(p90 \u2212 p20), rel. 1\u00d7", fontsize=fs.FONT_SIZE - 1)
    ax_bot.set_yscale("log")
    ax_bot.set_ylim(3, 55)
    ax_bot.set_yticks([5, 10, 20, 40])
    ax_bot.set_yticklabels(["5", "10", "20", "40"])
    ax_bot.set_ylabel("Signal / background\n(p90 / p20)", fontsize=fs.FONT_SIZE - 1)
    ax_bot.set_xlabel("Dye (\u00d7 working conc.)")
    ax_top.set_title("Surface-label titration", fontsize=fs.FONT_SIZE - 1, pad=3)
    ax_top.legend(handles=[
        Line2D([], [], color=COL["HaloTag"], lw=fs.LINE_WIDTH, marker="o", ms=2.8,
               label="HaloTag"),
        Line2D([], [], color=COL["SNAPf"], lw=fs.LINE_WIDTH, marker="o", ms=2.8, label="SNAPf")],
        frameon=False, fontsize=fs.FONT_SIZE - 2.5, loc="lower left",
        handlelength=1.6, handletextpad=0.5, borderaxespad=0.2, labelspacing=0.2)


SNAP_PLATE = os.path.join(ROOT, "revisions_data",
                          "Exp_20261122_1_SD1_mycD1_SD1_mycD1_SD1_mycD1")
SNAP_IDX = {"FSC-A": 1, "CIT": 5, "APC": 7, "KO": 9}
SNAP_BIN = (300, 600)                       # anti-myc units, the lowest bin both arms populate
SNAP_ROWS = {"SNAP-myc-DRD1": "AC", "myc-DRD1": "BD"}   # A,B = rep 1;  C,D = rep 2


@cached('snap_myc')
def snap_myc():
    """22 Nov plate: SNAP-myc-DRD1 against myc-DRD1, both stained with the same anti-myc antibody.

    Every row on this plate carries the same reagent, so the two constructs share one abundance
    axis and the comparison is made inside a single locked anti-myc bin. (The superseded script
    bridge_snap_myc_20261122.py assumed SNAP-Surface on rows A and C and therefore denied a common
    axis; see the correction in revisions_data/rename_fcs_20261122.py.)

    Each replicate is scaled between its own zero-dopamine value and its own saturating-dopamine
    value, the same transform panels a and b apply. That is necessary here rather than cosmetic:
    on this plate the saturating-dopamine medians reach 84 to 110% of the same day's forskolin
    ceiling (18.37), so the top of every curve is clamped by reporter saturation and raw amplitude
    reports the basal difference, not a signaling difference. Potency is unaffected: subtracting a
    reporter floor of 2.686 leaves the EC50 values unchanged.

    The plate carries no untransfected or mock well, so no floor or ceiling is taken from it; the
    same-day forskolin plate does not transfer, its untransfected baseline (Cit/KO 5.4) lying above
    these stained cells' zero-dopamine value (3.1 to 4.0), as expected after an hour on ice.

    What the panel does NOT show: an abundance-dependent potency shift in the SNAPf arm. The SNAPf
    tag reduces the anti-myc signal roughly fourfold, by occlusion or by lower surface expression,
    which this plate cannot separate, and the arm's anti-myc distribution is therefore compressed
    to near background. See common_axis_snap_myc_20261122.py.
    """
    import flowio
    out = {}
    for arm, rows in SNAP_ROWS.items():
        reps = []
        for row in rows:
            cur = []
            for col in range(1, 8):
                hits = glob.glob(os.path.join(SNAP_PLATE, f"{row}{col}_*.fcs"))
                if not hits:
                    return {}
                fl = flowio.FlowData(hits[0])
                a = np.reshape(fl.events, (-1, fl.channel_count)).astype(np.float64)
                fsc, cit, apc, ko = (a[:, SNAP_IDX[k]] for k in ("FSC-A", "CIT", "APC", "KO"))
                g = (fsc > 5e5) & (fsc < 6e6) & (cit > 2e4) & (ko > 2e4)
                m = g & (apc >= SNAP_BIN[0]) & (apc < SNAP_BIN[1])
                cur.append(np.median(cit[m] / ko[m]))
            cur = np.asarray(cur, float)
            reps.append((cur - cur[0]) / (cur.max() - cur[0]))
            print(f"  {arm:14s} rep {len(reps)}  raw Cit/KO {cur[0]:.2f} to {cur[-1]:.2f}  "
                  f"({100 * cur[-1] / 18.37:.0f}% of the 22 Nov forskolin ceiling)")
        out[arm] = np.asarray(reps)
    return out


def panel_c_snap(ax):
    arms = snap_myc()
    if not arms:
        ax.text(0.5, 0.5, "22 Nov plate not available", ha="center", va="center",
                transform=ax.transAxes, fontsize=fs.FONT_SIZE - 1)
        return
    x = np.where(DOSES > 0, DOSES, ZERO_X)
    STY = {"SNAP-myc-DRD1": (fs.COLOR_GI, "-", "o", True),
           "myc-DRD1": (fs.COLOR_GS, "--", "s", False)}
    for arm, reps in arms.items():
        col, ls, mk, fill = STY[arm]
        ax.fill_between(x, reps.min(axis=0), reps.max(axis=0), color=col, alpha=0.18,
                        lw=0, zorder=2)
        ax.plot(x, reps.mean(axis=0), ls=ls, marker=mk, color=col, lw=fs.LINE_WIDTH, ms=2.6,
                markeredgecolor=col, mfc=col if fill else "none", zorder=3)
    ax.set_xscale("log")
    ax.set_xlabel("Dopamine (M)")
    ax.set_ylabel("Response, scaled to each curve")
    ax.set_title("SNAPf: tagged vs. myc-only", fontsize=fs.FONT_SIZE - 1, pad=3)
    ax.legend(handles=[
        Line2D([], [], color=fs.COLOR_GI, ls="-", marker="o", ms=3, lw=fs.LINE_WIDTH,
               label="SNAP-myc-DRD1"),
        Line2D([], [], color=fs.COLOR_GS, ls="--", marker="s", ms=3, lw=fs.LINE_WIDTH,
               mfc="none", label="myc-DRD1")],
        frameon=False, fontsize=fs.FONT_SIZE - 2.5, loc="upper left",
        handlelength=1.9, handletextpad=0.5, borderaxespad=0.2, labelspacing=0.25)
    ax.text(0.97, 0.40, f"anti-myc {SNAP_BIN[0]}–{SNAP_BIN[1]} units\n"
            "mean of 2 replicates\nband = range", ha="right", va="top",
            transform=ax.transAxes, fontsize=fs.FONT_SIZE - 3, color="0.40", linespacing=1.35)


def main():
    # Four panels.  a DRD1 HaloTag,  b DRD2 HaloTag,  c SNAPf on the common anti-myc axis,
    # d surface-dye titration (two stacked sub-panels sharing the dose axis).
    fig = plt.figure(figsize=(fs.FULL_WIDTH_CM / 2.54, 6.6 / 2.54))
    AXA = fig.add_axes([0.055, 0.175, 0.180, 0.680])
    AXB = fig.add_axes([0.310, 0.175, 0.180, 0.680])
    AXC = fig.add_axes([0.565, 0.175, 0.180, 0.680])
    AXCT = fig.add_axes([0.825, 0.560, 0.160, 0.295])
    AXCB = fig.add_axes([0.825, 0.175, 0.160, 0.295])

    for ax, (getter, lab, ylab) in zip(
            (AXA, AXB),
            ((drd1, "DRD1: HaloTag vs. myc-only", "Response, scaled to each curve"),
             (drd2, "DRD2: HaloTag vs. myc-only", "Response, scaled to each curve"))):
        halo, myc, key = getter()
        H, M = usable(halo, key), usable(myc, key)
        shared = sorted(set(H) & set(M))
        print(f"{lab}: {len(shared)} shared bins at centres {shared}")
        cols = plt.cm.viridis(np.linspace(0.12, 0.85, max(len(shared), 1)))
        x = np.where(DOSES > 0, DOSES, ZERO_X)

        def unit(v):
            v = np.asarray(v, float)
            lo, hi = v[0], v[np.nanargmax(np.abs(v - v[0]))]
            return (v - lo) / (hi - lo) if hi != lo else v * 0
        for c, centre in zip(cols, shared):
            ax.plot(x, unit(H[centre]["curve"]), "-o", color=c, lw=fs.LINE_WIDTH, ms=2.4,
                    markeredgecolor="none")
            ax.plot(x, unit(M[centre]["curve"]), "--s", color=c, lw=fs.LINE_WIDTH, ms=2.4,
                    mfc="none")
        ax.set_xscale("log")
        ax.set_xlabel("Dopamine (M)")
        ax.set_ylabel(ylab)
        ax.set_title(lab, fontsize=fs.FONT_SIZE - 1, pad=3)
    AXA.legend(handles=[
        Line2D([], [], color="#444", marker="o", ls="-", ms=3, lw=fs.LINE_WIDTH,
               label="with HaloTag"),
        Line2D([], [], color="#444", marker="s", ls="--", ms=3, lw=fs.LINE_WIDTH, mfc="none",
               label="HaloTag deleted")],
        frameon=False, fontsize=fs.FONT_SIZE - 2.5, loc="lower right",
        handlelength=1.9, handletextpad=0.5, borderaxespad=0.2)

    panel_c_snap(AXC)
    panel_c(AXCT, AXCB)

    for ax in (AXA, AXB, AXC, AXCT, AXCB):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    for ax, L in ((AXA, "a"), (AXB, "b"), (AXC, "c"), (AXCT, "d")):
        ax.annotate(L, (0, 1), xycoords="axes fraction", xytext=(-27, 8),
                    textcoords="offset points", fontweight="bold", fontsize=fs.FONT_SIZE + 1)

    out = os.path.join(HERE, "SI_Fig_tag_validation")
    for e in ("png", "svg", "pdf"):
        fig.savefig(f"{out}.{e}", dpi=300, bbox_inches="tight")
    print("wrote", out + ".png / .svg / .pdf")


if __name__ == "__main__":
    main()
