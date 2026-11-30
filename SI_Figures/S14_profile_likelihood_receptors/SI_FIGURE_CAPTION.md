# Supplementary Figure SX (companion to Fig 2.4A)
## Profile-likelihood identifiability of operational-model fit parameters

**Figure.** Profile-likelihood Δχ² scans for the six fitted parameters
($n$, $K_m$, $m$, $A$, $y_0$, $\rho_0$) of the modified operational model
(Appendix Eq. A1.20) for each well-fit dopamine-receptor subtype
(rows: DRD1, DRD5, DRD2, DRD4). For each panel, one parameter is held
fixed on a grid around the panel-A point estimate (blue dotted) while
all remaining parameters are refit; the resulting weighted χ² is
reported as Δχ² = χ² − χ²_min. The 95% confidence cutoff (Δχ² = 3.84,
red dashed) gives a likelihood-based identifiability range that
complements the cell-level bootstrap intervals reported in
Supplementary Table S2.1. Sharp profiles indicate well-determined
parameters; flat profiles indicate parameters that the data cannot
constrain. DRD3 is omitted because its dose-response is silent in the
$\mathrm{G}\alpha_o$-deficient CHO-K1 background and the operational
model is not estimable.

**Reading the figure.** Receptors with more replicate dates and broader
expression ranges (DRD1, DRD2) yield narrow profile minima; DRD5 and
DRD4 show broader profiles, consistent with their fewer replicates
($n=4$ and $n=3$ dates respectively) and limited dynamic range
(DRD5: 2 valid expression bins after `pe_a_thresh` cutoff; DRD4: shallow
$\mathrm{G}\alpha_i$-only response). For DRD4, the wide profiles
quantify the lack of identifiability already noted by the bootstrap
intervals reaching the optimizer bounds. The $\rho_0$ profile of DRD4
sits at the lower bound and is not separable from zero.

**Method.** Profiles are computed by `Fig2_4/sensitivity/profile_likelihood.py`,
which re-uses the same data extraction, normalization, and gating
pipeline as the canonical Fig 2.4A fit. Implementation: 21 grid points
per parameter, ±0.7 fractional span (or ±10x for $K_m$ on a log grid),
warm-started from the panel-A point estimate. The 95% CI from the
Δχ² = 3.84 contour does not assume a Gaussian sampling distribution
and is therefore a useful complement to the bootstrap interval. Source
script and per-profile CSVs are reproducible from the deposit.

**Caveat.** The canonical panel-A optimizer minimizes a robust soft-L1
loss (`scipy.optimize.least_squares`, `loss="soft_l1"`); the Δχ² profile
here minimizes the raw weighted χ². For the well-determined parameters
($n$, $K_m$, $m$, $\rho_0$ in DRD1 and DRD2) the two intervals agree to
within bootstrap precision. For DRD2's $A$ and $y_0$ the chi²-minimum
profile recovers a slightly different point than the soft-L1 fit; the
profile shape and width remain a valid identifiability readout in
either case.
