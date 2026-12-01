# Adenylyl cyclases combinatorially integrate opposing dopamine receptor signals

Analysis code for Gregrowicz & Elowitz. Every figure panel in the paper is produced by code in
this repository.

- **Data:** see **[DATA.md](DATA.md)**. Some figures need a download, some need nothing.
- **Archive and all data:** CaltechDATA, **DOI 10.22002/g8586-gk090**

## Install

```bash
conda env create -f environment.yml && conda activate dopamine-comb
```

or with pip:

```bash
pip install -r _shared/requirements.txt
```

Python 3.11 or newer. A few minutes, mostly downloading. Developed on macOS (Apple Silicon and
Intel) and Linux. No special hardware; 8 GB of RAM is enough except for the 280 MB per-cell
parquet, which wants more.

## Run one figure

Every figure folder has a `RUN.md` with the command, what it writes, how long it takes and which
data it needs:

```bash
cd Figure_3/panel_B_DRD1_DRD2_baselines
cat RUN.md
```

Nothing needs editing first. Scripts find shared code and data by walking up to the
`.project_root` marker, so they work from a clone at any path. If a data tier is missing, the
script names the archive to download and where to put it.

## Check that it still reproduces

```bash
python3 tools/verify_reproduction.py --tier none      # no download needed, a minute
python3 tools/verify_reproduction.py                  # everything you have data for
```

This copies the repository to a scratch directory, re-runs each item there, and compares the
result against `CHECKSUMS.tsv`. Your own figures are never overwritten.

**What counts as reproduced:** every numeric output, meaning fitted parameters, result tables and
per-figure CSVs, matching exactly. Figure images are reported separately and are not treated as
failures, because the scripts save with `bbox_inches='tight'` and request Arial. On a machine
without Arial the figure is scientifically identical but a different number of pixels wide.

## Layout

```
Figure_2/ ... Figure_6/     one folder per figure, split by panel
SI_Figures/S01 ... S14      one folder per supplementary figure, numbered as in the paper
Tables/                     supplementary tables
_shared/src/                shared modules: the model, gating, plot style
MANIFEST.csv                every display item, its folder, command and data tier
DATA.md                     the data tiers and where to unpack them
CHECKSUMS.tsv               recorded output hashes, used by the verifier
PARAMETER_PROVENANCE.md     where code and Supplementary Tables differ, and by how much
tools/make_run_docs.py      regenerates every RUN.md from MANIFEST.csv
tools/verify_reproduction.py  the reproduction check
```

Figures 1 and 7 are not here. Figure 1 is a drawn schematic with no code behind it, and Figure 7
is a network diagram refined by hand for publication. `SI_Figures/_retired/` holds two figures
dropped during revision, kept so their removal is auditable.

## Parameter provenance

Two sets of parameter values differ from the way the Supplementary Tables describe them, and are
documented rather than changed so that this code reproduces every published figure exactly. Both
were measured and neither affects a conclusion. See
**[PARAMETER_PROVENANCE.md](PARAMETER_PROVENANCE.md)**.

## Two cautions

**Some scripts read another script's source text** and execute part of it, slicing at a literal
comment marker. The `RUN.md` of each affected folder says so. Reformatting those files, or editing
the marker comments, changes what runs. They are left exactly as they were when the figures were
made.

**Two figures ship cached series.** Supplementary Figures 5 and 9 are computed from per-well
arrays that are far larger than the few dozen numbers they plot, and Supplementary Figure 9 draws
on plates that are not part of this deposit. For both, the plotted series are cached as JSON in the
folder's `cache/`, so the figure rebuilds as deposited. If the source arrays are present the
scripts recompute from them and refresh the cache instead; both routes give a pixel-identical
figure.

## Every display item

| Item | Folder | Run | Data needed |
|---|---|---|---|
| Figure 2 | `Figure_2/DRD1_titration_3panel` | `jupyter lab Fig2_DRD1_titration_3panel.ipynb` | gated |
| Figure 3B | `Figure_3/panel_B_DRD1_DRD2_baselines` | `jupyter lab Fig3B_DRD1_DRD2_baselines.ipynb` | gated |
| Figure 3D | `Figure_3/panel_D_DRD1_siGNAS_curves` | `jupyter lab Fig3D_DRD1_siGNAS.ipynb` | gated |
| Figure 3E | `Figure_3/panel_E_master_curve_collapse` | `jupyter lab Fig3E_master_curve_collapse.ipynb` | gated |
| Figure 4 | `Figure_4` | `python3 fig4_model_selection.py` | gated |
| Figure 5B qPCR | `Figure_5/panel_a_qPCR` | `jupyter lab panel_4a_qpcr.ipynb` | processed |
| Figure 5B fit | `Figure_5/panel_b_DRD1_perAC_fit` | `jupyter lab panel_B.ipynb` | processed |
| Figure 5C | `Figure_5/panel_bc_DRD1_doseresponse` | `jupyter lab panel_BC.ipynb` | processed |
| Figure 5C predict | `Figure_5/panel_c_DRD1_doubles_predict` | `jupyter lab panel_C.ipynb` | processed |
| Figure 5D | `Figure_5/panel_d_DRD2_doseresponse` | `jupyter lab panel_D_WT_AC6only.ipynb` | processed |
| Figure 5E | `Figure_5/panel_e_combo_predict` | `jupyter lab panel_E.ipynb` | processed |
| Figure 6A | `Figure_6/panels_standalone` | `python3 panel_A_composition_CB2.py` | processed |
| Figure 6B | `Figure_6/panels_source/panel_ab_da_aden_joint` | `python3 Fig6B_AC_legend_CB.py` | processed |
| Figure 6CDE | `Figure_6/panel_cd_msn_triptych` | `python3 triptych_combined.py` | processed |
| Figure 6 pipeline | `Figure_6/coexpression_enrichment/cellxgene_pipeline` | `jupyter lab 01_discover_datasets.ipynb` | census |
| SI Fig 1 | `SI_Figures/S01_reporter_RNAseq` | `jupyter lab SI_Fig_S01_reporter_RNAseq.ipynb` | none |
| SI Fig 2 | `SI_Figures/S02_kinetics` | `python3 SI_kinetics_DRD1.py` | gated |
| SI Fig 3 | `SI_Figures/S03_unlabeled_cells_antagonist` | `python3 -I analyze.py && python3 -I make_untransfected_antagonist_figure.py` | none |
| SI Fig 4 | `SI_Figures/S04_knockdown_RNAseq` | `python3 SI_Fig_S04_knockdown_RNAseq.py` | none |
| SI Fig 5 | `SI_Figures/S05_cross_detector_calibration` | `python3 SI_Fig_cross_detector.py` | none |
| SI Fig 6 | `SI_Figures/S06_AC6_forskolin_control` | `python3 render_S06_AC6_forskolin.py` | processed |
| SI Fig 7 | `SI_Figures/S07_eMSN_robustness` | `python3 SI_Fig_S07_eMSN_robustness.py` | processed |
| SI Fig 8 | `SI_Figures/S08_Drosophila_AC` | `python3 plot_fly_dotplot.py` | processed |
| SI Fig 9 | `SI_Figures/S09_tag_validation_dye_titration` | `python3 SI_Fig_tag_validation.py` | none |
| SI Fig 10 | `SI_Figures/S10_binding_affinity` | `jupyter lab SI_affinity_unfiltered.ipynb` | none |
| SI Fig 11 | `SI_Figures/S11_gating_strategy` | `python3 render_S11_gating.py` | raw |
| SI Fig 12 | `SI_Figures/S12_sensor_expression` | `python3 make_sensor_expression_figure.py` | none |
| SI Fig 13 | `SI_Figures/S13_profile_likelihood_AC` | `python3 profile_likelihood.py` | processed |
| SI Fig 14 | `SI_Figures/S14_profile_likelihood_receptors` | `python3 profile_likelihood.py` | processed |
| Controls | `SI_Figures/controls_ascorbate_forskolin` | `python3 make_ascorbate_figure.py` | processed |


## Licence

BSD 2-Clause. See [LICENSE](LICENSE).
