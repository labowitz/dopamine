#!/usr/bin/env python3
"""
Extract Drosophila adenylyl-cyclase (AC) expression profiles, split by
Dop1R1/Dop2R co-expression group, per annotated cell type, from the Fly Cell
Atlas (FCA) head 10x dataset.

Input  : ../../s_fca_biohub_head_10x.h5ad  (legacy AnnData; raw counts in raw.X,
         per-cell totals in obs['n_counts'], cell types in obs['annotation'])
Outputs:
  fly_AC_coexp_groups.csv          -> data for the dot-plot figure (per cell type x
                                      co-expression group x AC gene: pct_det + mean
                                      log-normalized expression)
  fly_AC_receptor_profiles_ALL.csv -> per-cell-type pct_det + mean CPM for receptors
                                      and ACs (all 82 annotated cell types)

Method:
  - cell type             = obs['annotation']
  - CPM(gene,cell)        = raw_count / n_counts * 1e6
  - log-norm(gene,cell)   = ln(1 + raw_count / n_counts * 1e4)   (scanpy normalize_total
                            target_sum 1e4 + log1p)
  - pct_det(gene,group)   = 100 * fraction of cells with raw_count > 0
  - co-expression group   = Both / Dop1R1-only / Dop2R-only / Neither, by detection
                            (count > 0) of Dop1R1 and Dop2R.
  - co-exp %              = 100 * (#Both) / (#cells of that type)
"""
from pathlib import Path
import numpy as np
import pandas as pd
import h5py

H5AD = Path("../../../s_fca_biohub_head_10x.h5ad")  # repo root (Thesis Writing/)
RECEPTORS = ["Dop1R1", "Dop1R2", "Dop2R", "DopEcR"]
CYCLASES = ["rut", "Ac76E", "Ac78C", "Ac13E", "Ac3"]
AC_ROWS = ["rut", "Ac78C", "Ac3", "Ac13E", "Ac76E"]   # display order (top->bottom)
GENES = RECEPTORS + CYCLASES
GROUPS = ["Both", "Dop1R1-only", "Dop2R-only", "Neither"]
# top Dop1R1/Dop2R co-expressing cell types (dopaminergic neuron dropped: n=25)
PANELS = ["gamma Kenyon cell", "alpha'/beta' Kenyon cell", "alpha/beta Kenyon cell",
          "dopaminergic PAM neuron", "octopaminergic/tyraminergic neuron"]

def main():
    f = h5py.File(H5AD, "r")
    codes = f["obs"]["annotation"][:]
    cats = [c.decode() if isinstance(c, bytes) else c
            for c in f["uns"]["annotation_categories"][:]]
    celltype = np.array([cats[i] if 0 <= i < len(cats) else "NA" for i in codes])
    n_counts = f["obs"]["n_counts"][:].astype(float)

    gene_syms = np.array([g.decode() if isinstance(g, bytes) else g
                          for g in f["raw.var"]["index"][:]])
    col_of = {g: int(np.where(gene_syms == g)[0][0]) for g in GENES}
    X = f["raw.X"]; indptr = X["indptr"][:]; data = X["data"]; indices = X["indices"]
    ncell = len(codes)

    def column(j):
        s, e = indptr[j], indptr[j + 1]
        v = np.zeros(ncell, dtype=float); v[indices[s:e]] = data[s:e]; return v

    counts = {g: column(col_of[g]) for g in GENES}
    cpm = {g: counts[g] / n_counts * 1e6 for g in GENES}
    lognorm = {g: np.log1p(counts[g] / n_counts * 1e4) for g in GENES}

    # ---- table 1: per-cell-type receptor + AC summary (all cell types) ----
    rows = []
    for ct in pd.unique(celltype):
        m = celltype == ct
        if m.sum() == 0:
            continue
        for g in GENES:
            rows.append({"cell_type": ct, "gene": g, "n": int(m.sum()),
                         "pct_det": round(100 * float(np.mean(counts[g][m] > 0)), 2),
                         "mean_CPM": round(float(np.mean(cpm[g][m])), 2)})
    pd.DataFrame(rows).to_csv("fly_AC_receptor_profiles_ALL.csv", index=False)

    # ---- table 2: AC profile by co-expression group, for the figure panels ----
    grp_rows = []
    for ct in PANELS:
        m = celltype == ct
        ntot = int(m.sum())
        d1 = counts["Dop1R1"][m] > 0; d2 = counts["Dop2R"][m] > 0
        coexp_pct = round(100 * float(np.mean(d1 & d2)), 1)
        gmask = {"Both": d1 & d2, "Dop1R1-only": d1 & ~d2,
                 "Dop2R-only": ~d1 & d2, "Neither": ~d1 & ~d2}
        for grp in GROUPS:
            gm = gmask[grp]; ng = int(gm.sum())
            for gene in AC_ROWS:
                c = counts[gene][m][gm]; ln = lognorm[gene][m][gm]
                grp_rows.append({
                    "cell_type": ct, "coexp_pct": coexp_pct, "n_total": ntot,
                    "group": grp, "n": ng, "gene": gene,
                    "pct_det": round(100 * float(np.mean(c > 0)) if ng else 0.0, 2),
                    "mean_lognorm": round(float(np.mean(ln)) if ng else 0.0, 4)})
    pd.DataFrame(grp_rows).to_csv("fly_AC_coexp_groups.csv", index=False)

    # ---- table 3: whole-cell-type receptor + AC summary for the panel cell types ----
    SUMMARY_GENES = ["Dop1R1", "Dop2R", "Dop1R2", "DopEcR"] + AC_ROWS
    ct_rows = []
    for ct in PANELS:
        m = celltype == ct; ntot = int(m.sum())
        d1 = counts["Dop1R1"][m] > 0; d2 = counts["Dop2R"][m] > 0
        coexp = round(100 * float(np.mean(d1 & d2)), 1)
        for g in SUMMARY_GENES:
            ct_rows.append({
                "cell_type": ct, "coexp_pct": coexp, "n_total": ntot, "gene": g,
                "kind": "receptor" if g in ("Dop1R1", "Dop2R", "Dop1R2", "DopEcR") else "AC",
                "pct_det": round(100 * float(np.mean(counts[g][m] > 0)), 2),
                "mean_lognorm": round(float(np.mean(lognorm[g][m])), 4),
                "mean_CPM": round(float(np.mean(cpm[g][m])), 2)})
    pd.DataFrame(ct_rows).to_csv("fly_celltype_AC_summary.csv", index=False)
    print(f"Wrote fly_AC_coexp_groups.csv, fly_celltype_AC_summary.csv ({len(PANELS)} "
          f"cell types) and fly_AC_receptor_profiles_ALL.csv.")

    # quick check: gamma KC 'Both' rut mean log-norm (expect ~3.3, bright)
    m = celltype == "gamma Kenyon cell"
    d1 = counts["Dop1R1"][m] > 0; d2 = counts["Dop2R"][m] > 0
    both = d1 & d2
    print(f"  check: gamma KC Both n={int(both.sum())}, "
          f"rut mean_lognorm={np.mean(lognorm['rut'][m][both]):.2f}, "
          f"rut pct_det={100*np.mean(counts['rut'][m][both]>0):.1f}")

if __name__ == "__main__":
    main()
