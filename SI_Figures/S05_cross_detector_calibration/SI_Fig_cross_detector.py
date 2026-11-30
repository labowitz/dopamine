#!/usr/bin/env python3
"""Supplementary figure: calibration of the cross-detector conversion s_SNAP.

  a  Tag swap. The co-expression experiment run in both tag orientations. Shown at saturating
     dopamine on the common abundance scale at the shipped s_SNAP = 3.48.
  b  Potency against receptor abundance, same receptor labeled with each tag in turn, four
     independent sessions. SNAP curves shifted by each session's own fitted conversion.
  c  Sensitivity of the Figure 4 model comparison to s_SNAP.

The swap estimator is NOT reimplemented here: the script executes
revisions_analysis/alpha/step8_tagswap_upperbins.py up to its print-out section and uses that
file's prep(), grid, minimum cell count and measured backgrounds, so this figure cannot drift
from the value quoted in the paper.

Panel a is drawn at a SINGLE dopamine concentration, not pooled over doses. The two orientations
differ at zero dopamine by about 15% (a baseline difference between the two construct pairs, not
a scaling error: it vanishes as dopamine rises, 2.00 units at dose 0 against 0.08 at 10 uM).
Pooling over doses carried that offset into the display and made one panel look systematically
dim. Excluding dose 0 from the estimator moves the result from 3.49 to 3.55, so the offset does
not materially bias the calibration.

Run from the repository root.
"""
import io
import contextlib
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))

# Repository root, from the .project_root sentinel, so this works from a clone
# at any depth. Previously this walked four levels up into the authors' working
# tree and imported the two analysis steps from a folder outside the deposit;
# those two files now live in vendored/ beside this script.
_p = HERE
while _p != os.path.dirname(_p) and not os.path.exists(os.path.join(_p, ".project_root")):
    _p = os.path.dirname(_p)
REPO_ROOT = _p if os.path.exists(os.path.join(_p, ".project_root")) \
    else os.path.abspath(os.path.join(HERE, "..", ".."))
VENDORED = os.path.join(HERE, "vendored")

# step8 resolves "_shared/src" and "DataRaw_fcs_eflq_npy/RawDataThesis" relative
# to the working directory, so run from whichever root holds both. In a clone
# that is the repository root once the raw archive is unpacked there; in the
# authors' tree it is the directory above the deposit.
_needs = ("_shared/src/qc_diagnostics.py", "DataRaw_fcs_eflq_npy/RawDataThesis")

def _candidates(start):
    """start, then each ancestor up to the filesystem root."""
    c = start
    while True:
        yield c
        parent = os.path.dirname(c)
        if parent == c:
            return
        c = parent

_searched = list(_candidates(REPO_ROOT))
WORKDIR = next(
    (c for c in _searched
     if all(os.path.exists(os.path.join(c, n)) for n in _needs)),
    None)
if WORKDIR is not None:
    os.chdir(WORKDIR)
else:
    # The raw per-well arrays are not here. The series this figure plots are
    # cached in cache/, so it still builds; see RUN.md and DATA.md for how to
    # fetch the raw tier (dopamine_paper_data_fcs.zip, DOI 10.22002/g8586-gk090)
    # if you want to recompute them.
    print("note: DataRaw_fcs_eflq_npy/RawDataThesis not found, using cache/")
sys.path.insert(0, os.path.join(REPO_ROOT, "_shared", "src"))
sys.path.insert(0, HERE)
sys.path.insert(0, VENDORED)
import figure_style as fs                              # noqa: E402
from series_cache import cached                        # noqa: E402
import step9_superposition_common_range as sp          # noqa: E402

fs.apply_style()

S_SHIP = 3.48
SHOW_DOSE = 1e-5          # 10 uM: strong signal, orientations agree to 0.08 units
WINDOW = (200.0, 5000.0)

# ── step8's own estimator ────────────────────────────────────────────────────
_S8 = os.path.join(VENDORED, "step8_tagswap_upperbins.py")
_ns = {"__name__": "_step8", "__file__": _S8}


@cached('grid')
def _grid():
    """step8's bin grid and minimum cell count, from its own source."""
    if WORKDIR is None:
        return None
    _src = open(_S8).read()
    _cut = _src.index("EFFECT OF THE RAW-APC FLOOR")
    _src = _src[:_src.rindex("print(", 0, _cut)]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(_src, _S8, "exec"), _ns)
    return {"GRID": _ns["GRID"], "MINCELL": _ns["MINCELL"]}


_g = _grid()
GRID, MINCELL = np.asarray(_g["GRID"]), _g["MINCELL"]
NB = len(GRID) - 1

@cached('surfaces')
def surfaces(alpha, dose):
    """Per-orientation surface at ONE dopamine concentration: mean over wells of per-bin medians."""
    if WORKDIR is None:
        return None
    P = _ns["prep"](500.0, 297.0, _ns["PE_BG_MEAS"])
    out = {}
    for (date, kind, dz), wells in P.items():
        if dz != dose:
            continue
        for r, pe, apc in wells:
            ax = alpha * apc
            R1, R2 = (ax, pe) if kind == "SWAP" else (pe, ax)
            i1 = np.digitize(R1, GRID) - 1
            i2 = np.digitize(R2, GRID) - 1
            ok = (i1 >= 0) & (i1 < NB) & (i2 >= 0) & (i2 < NB)
            if not ok.any():
                continue
            code = i1[ok] * NB + i2[ok]
            rin = r[ok]
            for c in np.unique(code):
                m = code == c
                if m.sum() < MINCELL:
                    continue
                out.setdefault(kind, {}).setdefault(int(c), []).append(float(np.median(rin[m])))
    g = {}
    for kind, dd in out.items():
        arr = np.full((NB, NB), np.nan)
        for c, vs in dd.items():
            a_, b_ = divmod(c, NB)
            arr[b_, a_] = float(np.mean(vs))
        g[kind] = arr
    return g

# Figure 4 model comparison against s_SNAP.
# RECOMPUTED 24 Nov 2026 on the corrected qPCR fractions 0.656/0.113/0.231
# (see generate_fig3_v3.py). The previous table was measured on 0.634/0.139/0.227.
# The favoured model now changes sign across the range, so the last column is
# derived from dAICc rather than hardcoded.
SENS = [
    # s      R2 add  R2 coop R2 comp  dAICc vs additive  dAICc comp over coop
    ("3.0",  0.732,  0.847,  0.842,   196.6,   -9.3),
    ("3.48", 0.710,  0.839,  0.835,   208.6,   -6.9),
    ("4.5",  0.672,  0.822,  0.822,   226.5,    0.9),
    ("8.0",  0.578,  0.770,  0.788,   254.9,   32.0),
    ("14.0", 0.483,  0.701,  0.751,   271.2,   70.1),
]

@cached('session_s')
def session_curves():
    """Binned HALO and SNAP curves per session, and the fitted sensitivity ratio s.

    These four plates belong to the revision data set, which is not part of this
    deposit, so both the curves and the fits are cached.
    """
    try:
        curves = {k: (sp.curve(f, rh, "HALO", sp.EDGES_PE),
                      sp.curve(f, rs, "SNAP", sp.EDGES_APC))
                  for k, (f, rh, rs) in sp.SESS.items()}
    except Exception:
        return None
    svals = {k: sp.fit_s(h, sn, WINDOW)[0] for k, (h, sn) in curves.items()}
    # With the plates absent, sp.curve returns empty arrays rather than raising
    # and every fit comes back nan. Treat that as "no inputs" so the cached
    # values are used and are not overwritten with nan.
    if not all(len(h) and len(sn) for h, sn in curves.values()) \
            or not all(np.isfinite(v) for v in svals.values()):
        return None
    return {"curves": curves, "svals": svals}


def main():
    g = surfaces(S_SHIP, SHOW_DOSE)
    shared = np.isfinite(g["SWAP"]) & np.isfinite(g["STD"])
    union = np.isfinite(g["SWAP"]) | np.isfinite(g["STD"])
    print(f"panel a: {int(shared.sum())} shared bins, {int(union.sum())} populated in at least "
          f"one orientation, at {SHOW_DOSE:g} M dopamine")

    _sc = session_curves()
    curves, svals = _sc["curves"], _sc["svals"]
    print("panel b, per session:", {k: round(v, 2) for k, v in svals.items()})

    fig = plt.figure(figsize=(fs.FULL_WIDTH_CM / 2.54, 9.2 / 2.54))
    # explicit placement: the two orientations must sit adjacent to be comparable at a glance
    AX1 = fig.add_axes([0.070, 0.640, 0.158, 0.300])
    AX2 = fig.add_axes([0.250, 0.640, 0.158, 0.300])
    CAX = fig.add_axes([0.417, 0.640, 0.011, 0.300])
    AXB = fig.add_axes([0.565, 0.640, 0.390, 0.300])
    AXC = fig.add_axes([0.070, 0.030, 0.900, 0.395])

    # ── a: the two orientations, tight ───────────────────────────────────────
    _ed = np.log10(np.r_[GRID[:-1], 2e4])
    allv = np.concatenate([g[k][shared] for k in ("SWAP", "STD")])
    norm = Normalize(np.percentile(allv, 2), np.percentile(allv, 98))
    rr, cc = np.where(union)
    xl = (_ed[cc.min()], _ed[cc.max() + 1])
    yl = (_ed[rr.min()], _ed[rr.max() + 1])
    axs = []
    for i, (arm, t) in enumerate(zip(["SWAP", "STD"],
                                     ["SNAP-DRD1 + HALO-DRD2", "HALO-DRD1 + SNAP-DRD2"])):
        ax = (AX1, AX2)[i]
        cmap = plt.get_cmap("viridis").copy()
        cmap.set_bad("#dcdcdc")          # populated in the other orientation only
        im = ax.pcolormesh(_ed, _ed, np.ma.masked_invalid(np.where(union, g[arm], np.nan)),
                           cmap=cmap, norm=norm, shading="flat",
                           edgecolors="w", linewidth=0.3)
        ax.set_title(t, fontsize=fs.FONT_SIZE - 2, pad=3)
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_xlabel("DRD1 (log$_{10}$ PE-equivalent)", fontsize=fs.FONT_SIZE - 1)
        if i == 0:
            ax.set_ylabel("DRD2 (log$_{10}$ PE-equivalent)")
        else:
            ax.set_yticklabels([])
        ax.tick_params(labelsize=fs.FONT_SIZE - 2)
        sr, sc = np.where(shared)
        ax.add_patch(Rectangle((_ed[sc.min()], _ed[sr.min()]),
                               _ed[sc.max() + 1] - _ed[sc.min()],
                               _ed[sr.max() + 1] - _ed[sr.min()],
                               fill=False, ec="#d62728", lw=0.9, ls="--", zorder=5))
        axs.append(ax)
    cb = fig.colorbar(im, cax=CAX)
    cb.set_label("Cit/KO", fontsize=fs.FONT_SIZE - 1)
    cb.ax.tick_params(labelsize=fs.FONT_SIZE - 2)

    # ── b: potency against abundance ─────────────────────────────────────────
    axb = AXB
    cols = plt.cm.viridis(np.linspace(0.08, 0.82, len(curves)))
    for (k, (h, sn)), c in zip(curves.items(), cols):
        if len(h):
            axb.plot(np.log10(h[:, 0]), h[:, 1], "o-", ms=2.4, lw=fs.LINE_WIDTH, color=c)
        if len(sn) and np.isfinite(svals[k]):
            axb.plot(np.log10(sn[:, 0] * svals[k]), sn[:, 1], "s--", ms=2.4,
                     lw=fs.LINE_WIDTH, color=c, mfc="none")
    axb.axvspan(np.log10(WINDOW[0]), np.log10(WINDOW[1]), color="#cccccc", alpha=0.35, zorder=0)
    axb.set_xlabel("DRD1 abundance (log$_{10}$ PE-equivalent)")
    axb.set_ylabel("log$_{10}$ EC$_{50}$ (M)")
    axb.set_title("Potency against receptor abundance", fontsize=fs.FONT_SIZE - 1, pad=3)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    axb.legend(handles=[
        Line2D([], [], color="#444", marker="o", ls="-", ms=3.2, lw=fs.LINE_WIDTH,
               label="HALO-DRD1 (PE)"),
        Line2D([], [], color="#444", marker="s", ls="--", ms=3.2, lw=fs.LINE_WIDTH,
               mfc="none", label="SNAP-DRD1 (APC $\\times\\ s_{SNAP}$)"),
        Patch(fc="#cccccc", alpha=0.6, ec="none", label="window used for the fit")],
        frameon=False, fontsize=fs.FONT_SIZE - 2.5, loc="lower left",
        handlelength=1.8, handletextpad=0.5, borderaxespad=0.2, labelspacing=0.3)
    for s_ in ("top", "right"):
        axb.spines[s_].set_visible(False)

    # ── c: sensitivity table ─────────────────────────────────────────────────
    axc = AXC
    axc.axis("off")
    cols_h = ["$s_{SNAP}$", "R² additive", "R² cooperative", "R² composition",
              "ΔAICc vs additive", "ΔAICc vs cooperative", "favored"]
    rows = [[s, f"{a:.3f}", f"{c:.3f}", f"{d:.3f}", f"{e:.1f}", f"{f:+.1f}",
             "composition" if f > 0 else "cooperative"]
            for s, a, c, d, e, f in SENS]
    tb = axc.table(cellText=rows, colLabels=cols_h, cellLoc="center", loc="upper center")
    tb.auto_set_font_size(False)
    tb.set_fontsize(fs.FONT_SIZE - 1.5)
    tb.scale(1, 1.30)
    for (r_, c_), cell in tb.get_celld().items():
        cell.set_linewidth(0.4)
        cell.set_edgecolor("#bbbbbb")
        if r_ == 0:
            cell.set_text_props(weight="bold")
            cell.set_facecolor("#f0f0f0")
        elif rows[r_ - 1][0] == "3.48":
            cell.set_facecolor("#fdf0e3")
    axc.set_title("Sensitivity of the Figure 4 model comparison to $s_{SNAP}$ "
                  "(shaded row: value used)", fontsize=fs.FONT_SIZE - 1, loc="left", pad=6)

    for ax, L in ((axs[0], "a"), (axb, "b"), (axc, "c")):
        ax.annotate(L, (0, 1), xycoords="axes fraction", xytext=(-28, 10),
                    textcoords="offset points", fontweight="bold", fontsize=fs.FONT_SIZE + 1)

    out = os.path.join(HERE, "SI_Fig_cross_detector")
    for e in ("png", "svg", "pdf"):
        fig.savefig(f"{out}.{e}", dpi=300, bbox_inches="tight")
    print("wrote", out + ".png / .svg / .pdf")

if __name__ == "__main__":
    main()
