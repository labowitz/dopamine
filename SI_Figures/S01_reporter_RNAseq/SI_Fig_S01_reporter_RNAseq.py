"""
SI Figure S1 — baseline expression of dopamine receptors, G-alpha subunits and
adenylyl cyclases in the CHO-K1::cAMPinG1 reporter line.

Replaces the earlier figure, which was built from 2016 Cufflinks FPKM on the
parental CHO-K1 line (SI_Figures/_retired/CHO_RNAseq_2016_parental, superseded). This version uses
bulk RNA sequencing of the reporter line itself, from two independent batches.

Reproduce:
    cd SI_Figures/S01_reporter_RNAseq
    python SI_Fig_S01_reporter_RNAseq.py

Everything the script needs is in ./data. No network access, no shared imports
beyond the local copy of figure_style.py.
"""
import sys
import csv
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import figure_style as fs

DATA = HERE / "data"
STEM = "SI_Fig_S01_reporter_RNAseq"

# ---------------------------------------------------------------------------
# Libraries
#
# Two sequencing batches of the same reporter line. Bars use the three
# UNTREATED controls only. Non-targeting siRNA is not inert: all three
# expressed cyclases fall 30-40% relative to untreated, consistently in both
# batches (ADCY6 0.59/0.66, ADCY7 0.77/0.45, ADCY9 0.63/0.70), so including
# those libraries in the bars would understate the baseline cyclase pool.
#
# Detection is called on the SAME three untreated libraries as the bars: a gene
# is shown when it carries at least one read in all three. Changed 19 Nov 2026
# from "at least one read in at least five of seven baseline libraries", which
# returned an identical set of genes but required the reader to hold two
# different library sets in mind. No gene sits at 2 of 3, so the call is
# unambiguous.
#
# Full library table: data/sample_manifest.csv
# ---------------------------------------------------------------------------
BATCHES = {
    "8BNYLM": {
        "matrix": DATA / "8BNYLM-expression-matrix.tsv",
        "bars":   ["8BNYLM_1", "8BNYLM_8"],
        "base":   ["8BNYLM_1", "8BNYLM_8", "8BNYLM_2", "8BNYLM_14"],
    },
    "5XSKSK": {
        "matrix": DATA / "5XSKSK-expression-matrix.tsv",
        "bars":   ["5XSKSK_1"],
        "base":   ["5XSKSK_1", "5XSKSK_2", "5XSKSK_3"],
    },
}

MIN_LIBS_DETECTED = 3      # of the 3 untreated libraries, at least one read each

# GAPDH carries no gene_name in the CriGri annotation. Identified by its cDNA,
# which translates to the canonical GAPDH N-terminus MVKVGVNGFGRIGRLVTRAAFT and
# contains the reverse complement of the GAPDH reverse primer used for qPCR
# (Table 2). Not plotted here; kept so the mapping is recorded with the data.
GAPDH_GENE_ID = "ENSCGRG00001006857"

CATEGORIES = [
    ("Dopamine receptors",             ["DRD1", "DRD5", "DRD2", "DRD3", "DRD4"], "#888888"),
    (r"G$\alpha_{s/olf}$",             ["GNAS", "GNAL"],                         fs.COLOR_GS),
    (r"G$\alpha_{i}$ / G$\alpha_{o}$", ["GNAI1", "GNAI2", "GNAI3", "GNAO1"],     fs.COLOR_GI),
    ("Adenylyl cyclase",               [f"ADCY{i}" for i in range(1, 11)],       "#7B4FA6"),
]

def load_batch(cfg):
    """Return (gene -> row dict, cpm column index, count column index)."""
    df = pd.read_csv(cfg["matrix"], sep="\t")
    df["gene"] = df["gene_name"].astype(str).str.upper()
    df.loc[df["gene_id"] == GAPDH_GENE_ID, "gene"] = "GAPDH"
    return df

def summarise(gene, batches):
    """Mean CPM over bar libraries, range, total reads and detection count."""
    cpm, counts = [], []
    found = False
    for name, cfg in batches.items():
        df = cfg["_df"]
        hit = df[df["gene"] == gene]
        if hit.empty:
            continue
        found = True
        row = hit.iloc[0]
        cpm += [float(row[f"{lib}_cpm"]) for lib in cfg["bars"]]
        counts += [float(row[f"{lib}_count"]) for lib in cfg["bars"]]
    if not found:
        return None
    n_detected = sum(1 for c in counts if c >= 1)
    return {
        "mean_cpm": float(np.mean(cpm)),
        "min_cpm": float(np.min(cpm)),
        "max_cpm": float(np.max(cpm)),
        "cpm_values": cpm,
        "total_reads": int(sum(counts)),
        "n_detected": n_detected,
        "n_libraries": len(counts),
        "detected": n_detected >= MIN_LIBS_DETECTED,
    }

def build_table():
    for cfg in BATCHES.values():
        cfg["_df"] = load_batch(cfg)
    rows = []
    for category, genes, color in CATEGORIES:
        for gene in genes:
            s = summarise(gene, BATCHES)
            base = {"gene": gene, "category": category, "color": color}
            if s is None:
                base.update({"in_annotation": False, "detected": False,
                             "mean_cpm": np.nan, "min_cpm": np.nan, "max_cpm": np.nan,
                             "cpm_values": [], "total_reads": 0,
                             "n_detected": 0, "n_libraries": 0})
            else:
                base.update({"in_annotation": True, **s})
            rows.append(base)
    return pd.DataFrame(rows)

# Local typography and spacing overrides (19 Nov 2026). The shared style is 7 pt,
# which is correct for multi-panel main figures but too small for a single-panel
# SI figure at full width. Overridden here only, so other figures are unaffected.
FS_GENE  = 8.5     # gene names on the y axis
FS_AXIS  = 9.0     # x-axis label and tick labels
FS_CAT   = 9.5     # category labels at the right

def plot(tab):
    fs.apply_style()
    fig, ax = plt.subplots(figsize=(fs.FULL_WIDTH_CM / 2.54, 9.6 / 2.54))

    DETECT_FLOOR, ZERO_X, GAP = 0.02, 0.025, 0.45
    y = 0
    positions, cat_spans = [], []
    for category, genes, color in CATEGORIES[::-1]:
        block = tab[tab["category"] == category].iloc[::-1]
        bottom = y
        for _, row in block.iterrows():
            positions.append((y, row))
            y += 1
        cat_spans.append((y - 1, bottom, category, color))
        y += GAP

    for ypos, row in positions:
        color = row["color"]
        if not row["in_annotation"]:
            ax.plot([ZERO_X], [ypos], "o", mfc="none", mec=color, mew=0.6, ms=4)
            ax.text(DETECT_FLOOR * 1.4, ypos, "n/a", fontsize=fs.FONT_SIZE_TICK - 1,
                    va="center", ha="left", color=color)
            continue
        if not row["detected"]:
            ax.plot([ZERO_X], [ypos], "o", mfc="none", mec=color, mew=0.6, ms=4)
            continue
        ax.barh(ypos, max(row["mean_cpm"], DETECT_FLOOR) - DETECT_FLOOR,
                left=DETECT_FLOOR, color=color, edgecolor="none",
                height=0.78, alpha=0.85)
        if row["max_cpm"] > row["min_cpm"]:
            ax.plot([max(row["min_cpm"], DETECT_FLOOR),
                     max(row["max_cpm"], DETECT_FLOOR)], [ypos, ypos],
                    "-", color="#444444", lw=fs.LINE_WIDTH_THIN)
        pts = [v for v in row["cpm_values"] if v > 0]
        if pts:
            ax.plot(pts, [ypos] * len(pts), "o", ms=1.6, mfc="#222222",
                    mec="none", alpha=0.75, zorder=5)

    ax.set_xscale("log")
    ax.set_xlim(DETECT_FLOOR, 2000)
    ax.set_yticks([p for p, _ in positions])
    ax.set_yticklabels([r["gene"] for _, r in positions], fontsize=FS_GENE)
    ax.set_xlabel("Expression (CPM), CHO-K1 cAMP reporter cell line", fontsize=FS_AXIS)
    ax.tick_params(axis="x", labelsize=FS_AXIS)
    ax.set_ylim(-0.65, max(p for p, _ in positions) + 0.65)
    ax.grid(True, axis="x", which="major", lw=fs.LINE_WIDTH_THIN,
            color="#cccccc", alpha=0.6, zorder=0)
    ax.set_axisbelow(True)
    for side in ("right", "top"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(fs.LINE_WIDTH_THIN)
    ax.axvspan(DETECT_FLOOR, DETECT_FLOOR * 2.5, color="#e0e0e0", alpha=0.45, zorder=0)
    # Placed just above the axes frame in axes coordinates: at this compact height
    # there is no room for it inside the panel without colliding with DRD1.
    band_centre_ax = (np.log10(DETECT_FLOOR * 2.5 * DETECT_FLOOR) / 2
                      - np.log10(DETECT_FLOOR)) / (np.log10(2000) - np.log10(DETECT_FLOOR))
    ax.text(band_centre_ax, 1.012, "below detection", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=FS_GENE - 1, color="#666666")

    # Category brackets. x is in AXES coordinates and y in DATA coordinates, so the
    # gap between bracket and label is a fixed fraction of panel width. Multiplying
    # the data limit does not work here: on a log axis spanning five decades a
    # factor of 1.1 moves the label by well under 1% of the panel.
    from matplotlib.transforms import blended_transform_factory
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    BRACKET_X, LABEL_X = 1.015, 1.045
    for top, bottom, label, color in cat_spans:
        ax.plot([BRACKET_X, BRACKET_X], [bottom, top], transform=tr, clip_on=False,
                color=color, lw=1.6, solid_capstyle="butt", zorder=6)
        ax.text(LABEL_X, (top + bottom) / 2, label, transform=tr, clip_on=False,
                ha="left", va="center", color=color, fontsize=FS_CAT,
                fontweight="bold")

    fig.subplots_adjust(left=0.105, right=0.845, top=0.935, bottom=0.125)
    return fig

def main():
    tab = build_table()

    print(f"{'gene':8} {'CPM':>9} {'min':>8} {'max':>8} {'det':>6} {'reads':>7}  call")
    for _, r in tab.iterrows():
        if not r["in_annotation"]:
            print(f"{r['gene']:8} {'absent from annotation':>42}")
            continue
        call = "bar" if r["detected"] else "below detection"
        print(f"{r['gene']:8} {r['mean_cpm']:9.3f} {r['min_cpm']:8.3f} "
              f"{r['max_cpm']:8.3f} {r['n_detected']:3.0f}/{r['n_libraries']:<2.0f} "
              f"{r['total_reads']:7d}  {call}")

    fig = plot(tab)
    for ext in ("png", "svg", "pdf"):
        out = HERE / f"{STEM}.{ext}"
        fig.savefig(out, dpi=600, bbox_inches="tight")
        print(f"saved {out.name}")

    tab.drop(columns=["cpm_values", "color"]).to_csv(HERE / f"{STEM}.csv", index=False)
    print(f"saved {STEM}.csv")

if __name__ == "__main__":
    main()
