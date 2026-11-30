# Which parameter values produced which figure

Two places in this repository use parameter values that differ from the way the Supplementary
Tables describe them. **Both are documented here rather than changed**, so that the code
reproduces every published figure exactly. Each was measured, and neither affects a conclusion.

Verified 30 November 2026 by re-running the fits and the figure scripts and comparing output.

---

## 1. Figure 5D and Supplementary Table 6: the AC fractions

`Figure_5/panel_d_DRD2_doseresponse/src/fit_panel_d_gi.py` defines

```python
F6_WT, F7_WT, F9_WT = 0.634, 0.139, 0.227
```

The RT-qPCR adenylyl cyclase fractions were corrected to **0.656 / 0.113 / 0.231** on
24 November 2026. That correction was applied to
`Figure_4/data_pipeline/generate_fig3_v3.py`, and Figures 4 and 5F were re-rendered, but
`fit_panel_d_gi.py` was not updated. The Panel D fit in `panel_d_gi_results_2eps.json` dates from
6 May 2026 and so was made with the older fractions.

Seven scripts import `fractions()` from this file, including `panel_4bD_drd2_WT_AC6only.py`, which
renders the published Panel D, and `SI_Figures/S13_profile_likelihood_AC/profile_likelihood_panelD.py`.

**Measured.** Re-fitting on the corrected fractions:

| | ε6 | ε7 | global R² |
|---|---|---|---|
| as published (Supplementary Table 6) | 1.0500 | 0.5634 | 0.8528 |
| corrected fractions | 1.0500 | 0.5094 | 0.8524 |

ε6 is pinned at its 1.05 cap in both cases and does not move. ε7 falls from 0.56 to 0.51, which
remains well inside the published confidence interval [0, 1.05] and continues to support the
reported conclusion that AC7 is consistent with being Gαi-insensitive. R² changes by 0.0004.

---

## 2. Figures 5F and 6: the three-ε fit

`Figure_5/panel_e_combo_predict/src/panel_E_combo_predict.py`, the Figure 6 triptych scripts and
`SI_Figures/S07_eMSN_robustness` all load `panel_d_gi_results_gammaLocked.json`:

```
eps6 = 1.0896    eps7 = 0.5500    eps9 = 1.4032
```

Supplementary Table 11 lists ε9 as "fixed at zero (not identifiable)" for Figures 5F and 6, and
Supplementary Table 6 reports ε6 = 1.05 and ε7 = 0.56. The published figures were produced with
the values above. The alternative, `panel_d_gi_results_2eps.json`, holds the two-ε fit with
ε9 = 0 that the tables describe.

**Measured.** Re-running with the values the tables describe:

| Figure | as published | with ε9 = 0 | with the full table values |
|---|---|---|---|
| 5F, pooled R² over 847 bins | **0.881** | 0.884 | 0.884 |
| 6, panel C | — | identical | 444 px of 898,271 differ |
| 6, panel D | — | 4,533 px differ | 8,179 px differ |
| 6, panel E | — | 6,525 px differ | 12,030 px differ |

In Figure 6 the change is confined to the height of the eMSN plateaus in panels D and E. The peak
position, the non-monotonic shape, the separation between the AC2-present and ΔAC2 traces and the
adenosine effects are all preserved. Panel C is untouched by ε9 alone.

---

## Why these were left as they are

The manuscript was submitted before the discrepancies were found. Changing the code would make it
stop reproducing the published figures, which is worse for a reader than a documented difference
between a table and a parameter file. The numbers above are small enough that no claim in the
paper depends on which choice was made.

Anyone wanting the table-consistent version can point the Figure 5F and Figure 6 scripts at
`panel_d_gi_results_2eps.json` instead, and set the fractions in `fit_panel_d_gi.py` to
0.656 / 0.113 / 0.231. The expected differences are exactly those tabulated above.

## Everything else reproduces as described

Of 253 deposited parameter and result files, 252 regenerate byte-identically. The exception,
`SI_Fig_S01_reporter_RNAseq.csv`, was a notebook carrying a superseded detection rule and has been
brought in line with the script that produced the deposited file; the plotted values were already
identical.
