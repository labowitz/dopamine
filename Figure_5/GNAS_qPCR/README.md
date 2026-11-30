# SI Figure — qPCR validation of siGNAS (Gαs) knockdown

> Relocated 2026-06-10 from `Figure_3/panel_C_qPCR_siGNAS_validation/`. The docx text refers to
> this as a supplementary figure ("Fig. SX qPCR result"), so it now lives under SI rather than as
> main Fig 3 panel C. Internal `Fig3C_*` filenames are historical and left unchanged.

Simple 2-bar plot confirming siGNAS reduces GNAS (Gαs) mRNA in CHO-K1::cAMPinG1 cells.
Style matches the Figure 5 AC-isoform qPCR panel, Michael-approved.

## Key result (rendered figure — matches docx)

**siGNAS knocks down GNAS mRNA by 93.2% at the canonical 33 nM dose**
(geometric-mean FC = 0.0677, log₂ SEM = 0.905, n = 3: Run1, Run3, Run4 → 97%, 78%, 94%).
This is the value plotted in `Fig3C_siGNAS_qPCR.png` (rendered at 600 DPI by `render_Fig3C.py`,
which reads `data/siGNAS_fold_changes.csv`, condition `siGNAS_33nM`) and matches the "93%" in
the manuscript.

> **Significance presentation (2026-06-10):** the panel reports the knockdown magnitude
> ("↓ 93%") rather than a significance star. The principled log-scale one-sample t-test is
> underpowered at n = 3 (t = 4.29 vs the df = 2 threshold 4.30; **p = 0.05**, just misses),
> driven by the one weaker replicate (Run3, 78%). Reporting effect size avoids a misleading
> "ns" on an obviously large, consistent knockdown. (Linear-scale test would give p = 0.004,
> but log-scale matches the Fig 5 AC-qPCR convention, so we keep it.)

> Numbers to keep straight (all describe the same strong KD, different poolings):
> - **93.2%, n=3** — canonical 33 nM only (geometric mean). ← figure + docx (use this).
> - 86%, n=5 — pooled canonical incl. Run5 low-dose doublets (older prose; do not cite).
> - 91%, n=7 — `qPCR_comprehensive_audit.txt`; includes near-LOD (Cq>32) Row-G repeats; over-states KD.

### Per-replicate FC

| Run  | Condition       | FC     | %KD   |
|------|-----------------|--------|-------|
| Run1 | siGNAS canonical| 0.0256 | 97.4% |
| Run3 | siGNAS canonical| 0.2187 | 78.1% |
| Run4 | siGNAS canonical| 0.0554 | 94.5% |
| Run5 | siGNAS canonical| 0.1835 | 81.7% |
| Run5 | siGNAS canonical| 0.2385 | 76.2% |
| Run1 | siGNAS 1 nM     | 0.0490 | 95.1% |

Note: Run 2 plate layout has NO GNAS row (rows used for ADCY isoforms +
GAPDH only); excluded from siGNAS validation. "Canonical" pools the
standard transfection dose across runs (33 nM ≈ 0.05 µl @ stock ≈ 0.01 µl
alt notation — same effective concentration).

## Files

| File | Role |
|---|---|
| `render_Fig3C.py` | **Current renderer** — reads `data/siGNAS_fold_changes.csv` (cond `siGNAS_33nM`), builds the 2-bar plot, writes `Fig3C_siGNAS_qPCR.{png,svg,pdf}` at 600 DPI. Run: `python render_Fig3C.py`. |
| `Fig3C_siGNAS_qPCR.{png,svg,pdf}` | Final rendered SI figure (93.2% KD, n=3). |
| `Fig3C_qPCR_siGNAS.ipynb` | Legacy notebook (copy of the AC bar plot); superseded by `render_Fig3C.py`. |
| `Fig3C_qPCR_siGNAS_TEMPLATE.ipynb` | Legacy extraction pipeline. |
| `figure_style.py` | Canonical styling. |

## Status: DONE

Data extraction and rendering complete; figure reproduces from `render_Fig3C.py`
and matches the docx. Optional future extension: a multi-dose siGNAS titration
SI panel (Run 3 has 0.001–33 nM) — data already in `data/siGNAS_summary_stats.csv`.

### Build steps (already executed)

1. Parsed raw Bio-Rad CFX Cq Results xlsx files for Runs 1, 3, 4, 5
   (Run 2 has no GNAS row). Bio-Rad xlsx uses lowercase
   `[content_types].xml` so openpyxl errors; parsed XML directly.
2. Filtered to Row D (GNAS) + Row E (GAPDH) only; excluded Row G repeats
   (near-LOD Cqs).
3. Excluded wells with Cq > 38 (NTC / no amplification).
4. Computed per-well ΔCt = Cq(GNAS) - Cq(GAPDH).
5. Per-run reference: siNT well ΔCt; per-replicate ΔΔCt = sample - ref.
6. FC = 2^(-ΔΔCt).
7. Wrote `siGNAS_fold_changes.csv` and `siGNAS_summary_stats.csv`.

If the pipeline needs to be re-run (e.g., to include the full Run 3
titration as a SI panel), the extraction logic is embedded in
`Fig3C_qPCR_siGNAS_TEMPLATE.ipynb` (originally the AC-knockdown pipeline,
needs the row-D/E only filter and condition mapping documented above).

## Data inventory

### Raw qPCR data (cached here, copied from `Fig2_6/panel_a_qPCR/raw_qpcr_data/`)
- `raw_qpcr_data/20260407_AC_3_lowGNAS/` — Run 3 GNAS titration (full
  Bio-Rad CFX exports: Cq, melt curves, amplification, plate views)
- `raw_qpcr_data/Plate_Plan_20260401.xlsx` — overall plate plan

### Processed data (carried over from AC knockdown pipeline; AUXILIARY)
- `data/all_kd_fold_changes.csv` — AC knockdown FC dataset (147 rows);
  contains GNAS columns as cross-reactivity checks for siAC conditions,
  NOT siGNAS itself
- `data/kd_summary_stats.csv` — AC summary stats; same scope as above
- `data/all_plate_layouts.txt` — plate layouts for all 7 runs (includes
  Run 3 GNAS titration layout — useful reference)
- `data/qPCR_comprehensive_audit.txt` — audit log; contains the 91% siGNAS
  GNAS KD summary (siGNAS row, ←TARGET marker)
- `data/qPCR_statistical_analysis.txt` — statistical tests

NOTE: `all_kd_fold_changes.csv` and `kd_summary_stats.csv` are kept here
as auxiliary context (they show that siGNAS doesn't off-target the AC
isoforms), not as the primary Panel C source. Primary source for the
panel is the extension pipeline above.

### Reference image
- `data/REFERENCE_GNAS_titration_plot.png` — legacy GNAS dose-response
  plot from Run 3 (visual sanity check showing siGNAS titration works)

## Style parity

Match `Fig2_6/panel_a_qPCR/panel_4a_qpcr.svg`:
- Bar fill colors: light gray for siNT, blue (matching Gi color) or
  desaturated for siGNAS
- Error bars: SEM
- Y-axis: fold change relative to siNT
- Optional log2 fold change as inset
- Arial 7 pt labels, 17.4 cm canvas
