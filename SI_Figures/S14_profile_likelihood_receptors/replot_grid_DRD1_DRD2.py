#!/usr/bin/env python3
"""Rebuild the Figure S6 profile-likelihood grid with DRD1 and DRD2 only.

but `profile_grid.png` was last generated on 11 June 2026 and still carries four rows
(DRD1, DRD5, DRD2, DRD4). This replots from the cached per-parameter profile CSVs and
`profile_summary_table.csv`, so nothing is refitted and the retained curves are
bit-identical to the published ones.

With DRD5 and DRD4 gone, DRD2 becomes the SECOND row; the legend text was updated to
match in the same pass.

Run from this directory.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
THESIS_ROOT = HERE.parent.parent          # same resolution as profile_likelihood.py
sys.path.insert(0, str(THESIS_ROOT / "_shared"))
sys.path.insert(0, str(THESIS_ROOT / "_shared" / "src"))
sys.path.insert(0, str(HERE))

import figure_style as fs  # noqa: E402

fs.apply_style()

RECEPTORS = ["DRD1", "DRD2"]
PARAMS = ["n", "Km", "m", "A", "y0", "rho0"]

summ = pd.read_csv(OUT / "profile_summary_table.csv")

# plot_profile lives in the main script; import it without running main()
src = (HERE / "profile_likelihood.py").read_text()
ns = {"__name__": "_replot", "__file__": str(HERE / "profile_likelihood.py")}
exec(compile(src[: src.index("def main()")], "profile_likelihood.py", "exec"), ns)
plot_profile = ns["plot_profile"]

fig, axes = plt.subplots(
    len(RECEPTORS), len(PARAMS),
    figsize=(fs.cm_to_inch(17.4), fs.cm_to_inch(2.8 * len(RECEPTORS))),
    squeeze=False,
)

missing = []
for i, rec in enumerate(RECEPTORS):
    for j, p in enumerate(PARAMS):
        fp = OUT / f"profile_{rec}_{p}.csv"
        if not fp.exists():
            axes[i][j].set_visible(False)
            missing.append(fp.name)
            continue
        row = summ[(summ.receptor == rec) & (summ.param == p)]
        if row.empty:
            axes[i][j].set_visible(False)
            missing.append(f"{rec}/{p} (no summary row)")
            continue
        plot_profile(pd.read_csv(fp), float(row["point_estimate"].iloc[0]), p, rec, axes[i][j])

for ax in axes[:, 0]:
    ax.set_ylabel(r"$\Delta\chi^2$", fontsize=7)
fig.tight_layout()

for ext in ("svg", "png"):
    out = OUT / f"profile_grid.{ext}"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print("wrote", out)

print(f"rows: {' , '.join(RECEPTORS)}  ({len(RECEPTORS)} x {len(PARAMS)})")
if missing:
    print("MISSING:", ", ".join(missing))
