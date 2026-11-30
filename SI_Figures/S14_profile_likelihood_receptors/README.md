# Profile-likelihood sensitivity analysis (Fig 2.4A)

## What this does

For each receptor (DRD1, DRD5, DRD2, DRD4) and each fitted parameter
(`n`, `K_m`, `m`, `A`, `y_0`, `ρ_0`), the script holds the parameter
fixed at a grid of values around its point estimate, refits the rest,
and records the residual sum of squares. The resulting profile is
plotted as Δχ² = (RSS − RSS_min). The 95% confidence interval is the
parameter range where Δχ² < 3.841 (chi-square critical value, α = 0.05,
d.o.f. = 1).

## Why profile-likelihood

It's the most interpretable readout for nonlinear-regression parameter
identifiability:

- **Sharp profile** ⇒ the parameter is well-determined.
- **Flat profile** ⇒ the data cannot constrain that parameter; any
  value within the flat region fits the data equally well. This is the
  signature of a non-identifiable parameter (e.g., DRD3 in our setup,
  where every parameter is unconstrained because the dose-response
  is flat).
- **One-sided profile** ⇒ the parameter is bounded on one side but not
  the other (e.g., a maximum-effect parameter where the data only
  constrain the lower bound).

The Δχ² = 3.84 cutoff gives a 95% CI that does NOT assume parameter
symmetry — useful complement to the bootstrap CIs already reported in
the panel A fit, which assume the bootstrap distribution is roughly
Gaussian.

## How to run

```bash
cd Fig2_4/sensitivity
python profile_likelihood.py
```

Optional flags:

- `--receptor DRD1` — run a single receptor (default: all four with
  fits).
- `--n_points 25` — grid resolution per profile (default: 25).
- `--span 1.0` — sweep range, in fraction-of-point or log units
  (default: 1.0).

Total wall time: ~10–15 minutes for all four receptors × six parameters
× 25 grid points on a single core (~1500 fits).

## Outputs

| File | What it contains |
|---|---|
| `outputs/profile_<receptor>_<param>.csv` | (param_value, RSS, dchi2) for each grid point |
| `outputs/profile_summary_table.csv` | Point estimate, profile-likelihood 95% CI, and identifiability flag for each (receptor, parameter) |
| `outputs/profile_grid.{svg,png}` | Single SI-ready figure: rows = receptors, cols = parameters; each subplot shows the Δχ² profile with the point estimate (blue dotted), the 95% CI cutoff (red dashed at Δχ² = 3.84), and the achievable RSS surface |

## How this complements the bootstrap CI

The two methods give complementary information:

| Method | Output | Strengths |
|---|---|---|
| Bootstrap (cell-level resampling, 200 iter) | Asymmetric CI on each parameter | Captures cell-level noise; valid for any RSS landscape; preserves parameter correlations within each bootstrap iteration |
| Profile likelihood | Δχ² profile per parameter, 95% CI from cutoff | Reveals the shape of the likelihood surface; identifies non-identifiable parameters; doesn't assume Gaussian sampling distribution |

If both intervals agree, the parameter is well-determined and our
uncertainty estimate is robust. If they disagree (one wider than the
other), the difference tells us about the local likelihood geometry
(e.g., bootstrap might be sampling from a multimodal distribution while
profile-likelihood traces a single ridge).

## Methods cross-reference

§2.7.4 "Parameter fitting, model comparison, and uncertainty
quantification" already describes the bootstrap; once this analysis is
finalized it should add a sentence:

> *"As a complementary identifiability check, profile-likelihood
> Δχ² scans were performed for each fitted parameter (Supplementary
> Figure SX); the resulting 95% CIs are reported in Supplementary
> Table SY and qualitatively agree with the bootstrap intervals
> reported in Supplementary Table S2.1, confirming parameter
> identifiability for the well-fit DRD1, DRD5, and DRD2 receptors and
> documenting the unconstraint of DRD4 parameters under Gi-only
> coupling."*

(Wording for the user to revise or replace.)

## Caveats

- The script reuses the canonical data extraction pipeline (lifted into
  `_extract_helper.py` from cell 9 of `Fig2_4a_all_receptors.ipynb`) and
  the canonical fit infrastructure (`dm.fit_single_receptor`). Any
  normalization, gating, or model change there will change the
  profile-likelihood results too; re-run the analysis.
- DRD3 is silent in the Gαo-deficient CHO-K1 background; profiles are
  not generated.
- **Soft-L1 vs χ²:** the canonical panel-A optimizer minimizes a robust
  soft-L1 loss (`scipy.optimize.least_squares`, `loss="soft_l1"`),
  whereas the profile-likelihood here minimizes the raw weighted χ²
  (the relevant likelihood for the Δχ² = 3.84 cutoff). The two
  optima typically coincide for well-determined parameters but can
  differ slightly for parameters where outlier-bins contribute to the
  loss (notably DRD2's `A` and `y0`). The profile *shape* and *width*
  are valid in either case; only the absolute value of the canonical
  point estimate may sit a few percent off the chi²-minimum.
- Default sweep span is ±0.7 fractional (linear params) or ±0.7 log
  units (for `K_m`). Tighten with `--span` for well-determined
  parameters, loosen for sloppy ones. Default `--n_points 21`.
- DRD4 parameters are not all identifiable; profiles for `n`, `Km`, `m`
  are wide and `rho0` sits at its lower bound, consistent with the
  bootstrap CIs reaching the optimizer bounds.
