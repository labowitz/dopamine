# Supplementary Figure 14 — profile likelihood per-receptor

Identifiability scan for the Figure 3 per-receptor fits.

## Run it

```bash
cd SI_Figures/S14_profile_likelihood_receptors
python3 profile_likelihood.py
```

Reads processed tables that ship in the repository. No download.

Writes: profile CSVs and the grid figure

Typical run time: 10 to 15 min full, seconds with --smoke

> **Note.** Smoke-tested 26 Nov 2026 with --smoke. Reads the per-receptor point estimates from Tables/Table_S1_per_receptor_fits/; the old path into Fig2_4/ was broken and is fixed. Its outputs/ still holds DRD4 and DRD5 scans for receptors no longer in the paper. Use --smoke for a quick check.
