# Supplementary Figure 13 — profile likelihood per-AC

Identifiability scan for the Figure 5 joint per-cyclase fit.

## Run it

```bash
cd SI_Figures/S13_profile_likelihood_AC
python3 profile_likelihood.py
```

Reads processed tables that ship in the repository. No download.

Writes: profile CSVs and the grid figure

Typical run time: 10 to 15 min full, seconds with --smoke

> **Note.** Smoke-tested 26 Nov 2026 with --smoke: returns Vmax6 2.074 and Vmax7 8.506, matching the paper. Reads inputs from Figure_5/panel_b_DRD1_perAC_fit/ and Figure_5/panel_d_DRD2_doseresponse/, so run it from a full clone. profile_likelihood_panelD.py covers the Gai panel. Use --smoke for a quick check.
