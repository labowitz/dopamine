#!/usr/bin/env python3
"""Supplementary figure: bulk RNA-seq validation of the siRNA knockdowns.

                            second method, and the behaviour of non-targeted isoforms.

Panel A  log2 fold change of each adenylyl cyclase transcript and GNAS in every knockdown arm,
         against the non-targeting control of its own batch. Targeted genes carry a bold border,
         exactly as in Fig. 5B so the two methods can be read side by side.
Panel B  Gnas CPM for the non-targeting control and the siGNAS arm, both replicates, which is the

Everything the script needs is in ./data. No network access, no shared imports beyond the local
figure_style.py, so the folder is portable.

Excluded: 8BNYLM_13, the rep2 triple knockdown, which depletes none of its targets. See
data/README_8BNYLM_13_failed_triple_knockdown.md. The exclusion is driven by the qc_pass column
of data/sample_manifest.csv, not hard-coded here.

Sample labels: the rep2 non-targeting and siGNAS libraries were transposed in the 8BNYLM
delivery and are corrected in the manifest. See data/SAMPLE_LABEL_CORRECTION.md.
"""
import csv
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import figure_style as fs  # noqa: E402

fs.apply_style()

DATA = HERE / "data"
GENES = ["Adcy6", "Adcy7", "Adcy9", "Gnas"]
GENE_LABEL = {"Adcy6": "ADCY6", "Adcy7": "ADCY7", "Adcy9": "ADCY9", "Gnas": "GNAS"}

# Adcy7 sits at 1-8 counts in every 8BNYLM library at ~19 M reads, so a knockdown of it cannot be
# resolved at any practical depth. Shown, but hatched and excluded from any claim.
UNRESOLVABLE = {"Adcy7"}
MIN_CPM_FOR_CLAIM = 2.0

# ── data ──────────────────────────────────────────────────────────────────────
def read_matrix(path, prefix):
    cpm = {}
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            g = row.get("gene_name", "")
            if g in GENES:
                cpm[g] = {k: float(v) for k, v in row.items()
                          if k.startswith(prefix) and k.endswith("_cpm")}
    return cpm

CPM = {}
CPM.update({("1 (8BNYLM)", g): v for g, v in read_matrix(DATA / "8BNYLM-expression-matrix.tsv", "8BNYLM_").items()})
CPM.update({("2 (5XSKSK)", g): v for g, v in read_matrix(DATA / "5XSKSK-expression-matrix.tsv", "5XSKSK_").items()})

manifest = [r for r in csv.DictReader(open(DATA / "sample_manifest.csv"))]
kept = [r for r in manifest if r.get("qc_pass", "yes") != "no"]
dropped = [r["library"] for r in manifest if r.get("qc_pass", "yes") == "no"]

def targets(row):
    t = row["siRNA_target"]
    return set() if t == "none" else {x.strip().capitalize() for x in t.split("+")}

# non-targeting reference per batch: geometric mean of that batch's nt libraries
ref = {}
for batch in sorted({r["batch"] for r in kept}):
    nts = [r["library"] for r in kept if r["batch"] == batch and r["role"] == "non-targeting siRNA"]
    for g in GENES:
        vals = [CPM[(batch, g)][f"{lib}_cpm"] for lib in nts]
        vals = [v for v in vals if v > 0]
        ref[(batch, g)] = float(np.exp(np.mean(np.log(vals)))) if vals else np.nan

# knockdown arms, ordered to match Fig. 5B
ORDER = ["ADCY6", "ADCY7", "ADCY9", "ADCY6 + ADCY7", "ADCY6 + ADCY9", "ADCY7 + ADCY9",
         "ADCY6 + ADCY7 + ADCY9", "GNAS"]
SHORT = {"ADCY6": "si6", "ADCY7": "si7", "ADCY9": "si9", "ADCY6 + ADCY7": "si6+7",
         "ADCY6 + ADCY9": "si6+9", "ADCY7 + ADCY9": "si7+9",
         "ADCY6 + ADCY7 + ADCY9": "si6+7+9", "GNAS": "siGNAS"}

arms = []
for tgt in ORDER:
    libs = [r for r in kept if r["siRNA_target"] == tgt]
    if not libs:
        continue
    lfc, n = {}, len(libs)
    for g in GENES:
        vals = []
        for r in libs:
            v = CPM[(r["batch"], g)][f"{r['library']}_cpm"]
            rf = ref[(r["batch"], g)]
            if rf and rf > 0:
                vals.append(np.log2(max(v, 0.05) / rf))
        lfc[g] = float(np.mean(vals)) if vals else np.nan
    arms.append(dict(target=tgt, label=SHORT[tgt], n=n, lfc=lfc,
                     tgt=targets(libs[0]), batch=libs[0]["batch"]))

# ── figure ────────────────────────────────────────────────────────────────────
# Panel B (GNAS CPM) duplicates the siGNAS column of panel A; its numbers are reported in the
# figure legend instead. Pass --with-panel-b to draw it.
SHOW_PANEL_B = "--with-panel-b" in sys.argv
if SHOW_PANEL_B:
    fig = plt.figure(figsize=(fs.FULL_WIDTH_CM / 2.54, 7.4 / 2.54))
    gsx = fig.add_gridspec(1, 2, width_ratios=[2.45, 1.0], wspace=0.34,
                           left=0.085, right=0.985, top=0.855, bottom=0.215)
    axA = fig.add_subplot(gsx[0, 0])
    axB = fig.add_subplot(gsx[0, 1])
else:
    fig = plt.figure(figsize=(fs.FULL_WIDTH_CM * 0.74 / 2.54, 7.4 / 2.54))
    axA = fig.add_axes([0.130, 0.215, 0.850, 0.640])
    axB = None

# ---- Panel A: grouped bars, one group per arm, one bar per gene
nG = len(GENES)
w = 0.80 / nG
palette = {"Adcy6": "#8C4A1E", "Adcy7": fs.COLOR_GS, "Adcy9": "#C9A227", "Gnas": fs.COLOR_GI}

for ai, a in enumerate(arms):
    for gi, g in enumerate(GENES):
        x = ai + (gi - (nG - 1) / 2) * w
        y = a["lfc"][g]
        is_target = GENE_LABEL[g] in {t.upper() for t in a["target"].split(" + ")}
        faint = g in UNRESOLVABLE
        axA.bar(x, y, width=w * 0.92,
                color=palette[g], alpha=0.30 if faint else 0.95,
                edgecolor="black" if is_target else "none",
                linewidth=0.9 if is_target else 0.0,
                hatch="///" if faint else None, zorder=3)

axA.axhline(0, color="#444444", lw=fs.LINE_WIDTH_THIN, zorder=2)
axA.set_xticks(range(len(arms)))
axA.set_xticklabels([f"{a['label']}\n(n={a['n']})" for a in arms])
axA.set_ylabel("log$_2$ fold change vs non-targeting")
axA.set_xlim(-0.6, len(arms) - 0.4)
for s in ("top", "right"):
    axA.spines[s].set_visible(False)

handles = [Rectangle((0, 0), 1, 1, fc=palette[g], ec="none",
                     alpha=0.30 if g in UNRESOLVABLE else 0.95,
                     hatch="///" if g in UNRESOLVABLE else None) for g in GENES]
handles.append(Rectangle((0, 0), 1, 1, fc="white", ec="black", lw=0.9))
labels = [GENE_LABEL[g] + (" (below depth)" if g in UNRESOLVABLE else "") for g in GENES] + ["targeted"]
axA.legend(handles, labels, frameon=False, ncol=5, fontsize=fs.FONT_SIZE - 1,
           loc="lower center", bbox_to_anchor=(0.5, 1.00), handlelength=1.1,
           columnspacing=1.0, handletextpad=0.45)

pairs = []
for rep, nt_lib, kd_lib in (("rep 1", "8BNYLM_2", "8BNYLM_7"),
                            ("rep 2", "8BNYLM_14", "8BNYLM_9")):
    nt = CPM[("1 (8BNYLM)", "Gnas")][f"{nt_lib}_cpm"]
    kd = CPM[("1 (8BNYLM)", "Gnas")][f"{kd_lib}_cpm"]
    pairs.append((rep, nt, kd))

gm = float(np.exp(np.mean([np.log(p[2] / p[1]) for p in pairs])))
xs = np.arange(len(pairs))

if SHOW_PANEL_B:
    axB.bar(xs - 0.19, [p[1] for p in pairs], width=0.36, color="#9A9A9A", label="non-targeting", zorder=3)
    axB.bar(xs + 0.19, [p[2] for p in pairs], width=0.36, color=fs.COLOR_GI, label="siGNAS", zorder=3)
    for i, (rep, nt, kd) in enumerate(pairs):
        axB.annotate(f"−{100 * (1 - kd / nt):.1f}%", (i + 0.19, kd), textcoords="offset points",
                     xytext=(0, 3), ha="center", fontsize=fs.FONT_SIZE - 1, color=fs.COLOR_GI)
    axB.set_xticks(xs)
    axB.set_xticklabels([p[0] for p in pairs])
    axB.set_ylabel("GNAS (CPM)")
    axB.set_title("GNAS knockdown", loc="left", pad=12)
    axB.legend(frameon=False, fontsize=fs.FONT_SIZE - 1, loc="upper right", handlelength=1.1)
    for s in ("top", "right"):
        axB.spines[s].set_visible(False)

    axB.annotate(f"geometric mean {100 * (1 - gm):.1f}% depletion",
                 (0.5, -0.235), xycoords="axes fraction", ha="center",
                 fontsize=fs.FONT_SIZE - 1, color="#444444")

if SHOW_PANEL_B:
    for ax, letter in ((axA, "a"), (axB, "b")):
        ax.annotate(letter, (0.0, 1.0), xycoords="axes fraction", xytext=(-26, 12),
                    textcoords="offset points", fontweight="bold", fontsize=fs.FONT_SIZE + 1)

OUT = HERE / "SI_Fig_S04_knockdown_RNAseq"
for ext in ("png", "svg", "pdf"):
    fig.savefig(f"{OUT}.{ext}", dpi=300, bbox_inches="tight")

# ── source data ───────────────────────────────────────────────────────────────
with open(f"{OUT}.csv", "w", newline="") as f:
    wtr = csv.writer(f)
    wtr.writerow(["arm", "siRNA_target", "n_libraries", "gene", "log2_fold_change_vs_nt",
                  "targeted", "resolvable_at_this_depth"])
    for a in arms:
        for g in GENES:
            wtr.writerow([a["label"], a["target"], a["n"], GENE_LABEL[g], f"{a['lfc'][g]:.4f}",
                          "yes" if GENE_LABEL[g] in {t.upper() for t in a["target"].split(" + ")} else "no",
                          "no" if g in UNRESOLVABLE else "yes"])
    for rep, nt, kd in pairs:
        wtr.writerow([f"GNAS {rep}", "GNAS", 1, "GNAS CPM nt / siGNAS",
                      f"{nt:.2f} / {kd:.2f}", "yes", "yes"])

print(f"excluded libraries (qc_pass=no): {dropped or 'none'}")
print(f"arms plotted: {[a['label'] for a in arms]}")
print(f"GNAS depletion  rep1 {100*(1-pairs[0][2]/pairs[0][1]):.1f}%  "
      f"rep2 {100*(1-pairs[1][2]/pairs[1][1]):.1f}%  geometric mean {100*(1-gm):.1f}%")
print(f"wrote {OUT}.png / .svg / .pdf / .csv")

gm_all = gm
print("GNAS CPM, non-targeting vs siGNAS:")
for rep, nt, kd in pairs:
    print(f"  {rep}: {nt:7.1f} -> {kd:6.1f} CPM   ({100 * (1 - kd / nt):.1f}% depletion)")
print(f"  geometric mean {100 * (1 - gm_all):.1f}% depletion"
      f"   |  panel B drawn: {SHOW_PANEL_B}")
