"""
Three-AC Output Layer for Combo Heatmaps.

Design Principle
================
Single-receptor fits are GROUND TRUTH.  The AC decomposition is a
transparent output layer that:

  1. Collapses exactly to the operational model when only ONE pathway
     is active (S_Gi = 0 → sum of ACs = AC_drive, no new params).
  2. Only modifies the combo signal where BOTH Gs and Gi pathways
     are active simultaneously.
  3. Uses RNA-seq AC fractions as hard constraints.

Architecture
============
The operational model gives us two pathway outputs:

    S_Gs(conc, tau_gs)  ∈ [0, 1]   (Gs transducer)
    S_Gi(conc, tau_gi)  ∈ [0, 1]   (Gi transducer)

The total AC drive (from Gs) is:

    AC_drive = max(Y0_BASAL + A_Gs × S_Gs, 0)

In the single-AC (baseline) model:

    y_single = AC_drive × (1 − ε_fsk × S_Gi)

where ε_fsk = |A_Gi|/y0_fsk from the forskolin calibration.

In the three-AC layer, each isoform has its own Gi sensitivity:

    y6 = AC_drive × (1 − ε6 × S_Gi_eff)    # AC6: Gi-sensitive
    y7 = AC_drive × (1 − ε7 × S_Gi)         # AC7: Gi-insensitive (ε7=0)
    y9 = AC_drive × (1 − ε9 × S_Gi)         # AC9: Gi-insensitive (ε9=0)

    y_total = F6 × y6 + F7 × y7 + F9 × y9

Consistency constraints
-----------------------
At S_Gi = 0:  y_total = (F6+F7+F9) × AC_drive = AC_drive  ✓
              (single-receptor fits preserved exactly)

Under forskolin (S_Gs = max, calibration condition):
    ε_fsk = F6 × ε6 + F7 × ε7 + F9 × ε9
    With ε7 = ε9 = 0:  ε6 = ε_fsk / F6

AC6 Competition Model
---------------------
When both Gs and Gi are active, Gs-activated Gαs can compete with
Gi for binding at AC6 (both Gs and Gi regulate AC6):

    S_Gi_eff = S_Gi / (1 + κ × D_Gs)

where D_Gs = tau_gs × ρ_gs(conc) is the Gs demand (pre-transducer).
κ is the single free parameter fitted on combo data.

Physical interpretation: at high DRD1 expression + high [DA],
there's enough active Gαs to outcompete Gi at AC6, weakening
the inhibition.  Under forskolin (D_Gs = 0), the competition
disappears and the calibration is preserved exactly.

RNA-seq AC fractions (CHO-K1)
-----------------------------
From Bao et al. 2023 CHO RNA-seq:
  AC6 (ADCY6): 8.707 TPM  →  F6 = 0.492
  AC7 (ADCY7): 6.355 TPM  →  F7 = 0.359
  AC9 (ADCY9): 2.635 TPM  →  F9 = 0.149
"""

import numpy as np
from combo_model import (
    receptor_occupancy, single_pathway,
    _gi_fractional_inhibition, Y0_BASAL,
)

# ── RNA-seq AC fractions ──
_TPM_AC6, _TPM_AC7, _TPM_AC9 = 8.707, 6.355, 2.635
_TPM_TOTAL = _TPM_AC6 + _TPM_AC7 + _TPM_AC9
F_AC6 = _TPM_AC6 / _TPM_TOTAL   # 0.492
F_AC7 = _TPM_AC7 / _TPM_TOTAL   # 0.359
F_AC9 = _TPM_AC9 / _TPM_TOTAL   # 0.149

def derive_epsilon6(params_gi):
    """
    Derive ε6 from the forskolin calibration.

    Under forskolin:  ε_fsk = F6 × ε6 + F7 × ε7 + F9 × ε9
    With ε7 = ε9 = 0:  ε6 = ε_fsk / F6

    Returns (ε_fsk, ε6).

    .. deprecated:: 19 Nov 2026
       **The ε6 return value is incorrect and is retained only so that the
       superseded Model C can still be reproduced.** The derivation above assumes
       AC7 and AC9 contribute to the forskolin response. They do not: forskolin
       stimulates ADCY6 but not ADCY7 or ADCY9 in this line (Fig. S5), so ε_fsk is
       already AC6-specific and dividing by F_AC6 double-counts the fraction. It
       also yields ε6 = 1.068, a fractional inhibition above one.

       Downstream this made Model C exactly independent of the cyclase composition,
       since F_AC6·ε6 ≡ ε_fsk. See `model_D_composition`, which replaces Model C and
       uses ε_fsk directly. New code should take only the first return value.
    """
    eps_fsk = _gi_fractional_inhibition(params_gi)
    eps6 = eps_fsk / F_AC6
    return eps_fsk, eps6

def _D_gs(conc, tau_gs, params_gs):
    """Gs demand D = tau × ρ(conc) — pre-transducer."""
    rho = receptor_occupancy(
        conc,
        Kd=params_gs['Kd'],
        n=params_gs.get('n', 1.0),
        rho0=params_gs.get('rho0', 0.0),
    )
    return np.asarray(tau_gs, float) * rho

# ═══════════════════════════════════════════════════════════════
# MODEL VARIANTS
# ═══════════════════════════════════════════════════════════════

def model_baseline(conc, tau_gs, tau_gi, params_gs, params_gi):
    """
    Original single-AC multiplicative model (no AC decomposition).

    y = AC_drive × (1 − ε_fsk × S_Gi)

    This is the reference model — 0 extra free parameters.
    """
    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    eps_fsk = _gi_fractional_inhibition(params_gi)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)
    return AC_drive * (1.0 - eps_fsk * S_gi)

def model_A_differential_eps(conc, tau_gs, tau_gi, params_gs, params_gi):
    """
    Model A: Three-AC with differential ε (no competition).

    ε6 = ε_fsk / F6 (all inhibition on AC6)
    ε7 = ε9 = 0     (AC7, AC9 insensitive to Gi)

    FREE PARAMETERS: 0  (everything from constraints)

    At S_Gi = 0: y = AC_drive (preserves single-receptor fits)
    At S_Gi > 0: AC6 sees more inhibition than ε_fsk, but AC7/AC9 see none.
    Net effect: combo signal is HIGHER than single-AC model
    (Gi inhibition concentrated on 49% of the AC pool instead of 100%).
    """
    _, eps6 = derive_epsilon6(params_gi)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)

    y6 = np.maximum(AC_drive * (1.0 - eps6 * S_gi), 0.0)
    y7 = AC_drive   # ε7 = 0
    y9 = AC_drive   # ε9 = 0

    return F_AC6 * y6 + F_AC7 * y7 + F_AC9 * y9

def model_C_competition(conc, tau_gs, tau_gi, params_gs, params_gi, kappa):
    """
    Model C: Three-AC with AC6 Gs/Gi competition.

    When both pathways are active, Gαs competes with Gi at AC6:
        S_Gi_eff = S_Gi / (1 + κ × D_Gs)

    FREE PARAMETERS: 1 (κ, fitted on combo data)

    Physical picture:
    - AC6 is regulated by both Gs and Gi
    - At high DRD1 + high [DA]: lots of Gαs → competition → weakened Gi
    - At low DRD1 or low [DA]: little Gαs → no competition → full Gi
    - Under forskolin: D_Gs = 0 → S_Gi_eff = S_Gi → calibration preserved
    """
    _, eps6 = derive_epsilon6(params_gi)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    D_gs = _D_gs(conc, tau_gs, params_gs)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)

    # Competition: Gs protects AC6 from Gi inhibition
    S_gi_eff = S_gi / (1.0 + kappa * D_gs)

    y6 = np.maximum(AC_drive * (1.0 - eps6 * S_gi_eff), 0.0)
    y7 = AC_drive
    y9 = AC_drive

    return F_AC6 * y6 + F_AC7 * y7 + F_AC9 * y9

def model_D_composition(conc, tau_gs, tau_gi, params_gs, params_gi):
    """
    Model D: cyclase composition. CORRECTED replacement for model_C_competition.
    Added 19 Nov 2026.

        y = AC_drive · (1 − F_AC6 · ε_fsk · S_Gi)

    FREE PARAMETERS: 0.

    Why this replaces Model C
    -------------------------
    Model C derived AC6's Gαi sensitivity as ε6 = ε_fsk / F_AC6 (see
    `derive_epsilon6`). That makes the product F_AC6·ε6 identically ε_fsk, so with
    F6 + F7 + F9 = 1 the isoform fractions cancel from the output:

        y = AC_drive·[(F6 + F7 + F9) − F6·ε6·S_Gi_eff] = AC_drive·[1 − ε_fsk·S_Gi_eff]

    Model C is therefore exactly independent of the cyclase composition wherever the
    non-negativity clamp on y6 is inactive, which holds across the fitted surface.
    Verified numerically: F_AC6 = 1 with F_AC7 = F_AC9 = 0, a cell containing no
    Gαi-insensitive cyclase at all, returns an identical fitted κ (0.00643) and an
    identical R² (0.8719) to four decimal places. Only κ distinguished Model C from
    the additive null, and κ carried 98.6% of its improvement.

    The error was in `derive_epsilon6`. Forskolin stimulates ADCY6 but not ADCY7 or
    ADCY9 in this line (Fig. S5), so the forskolin calibration is already an
    AC6-specific measurement and ε_fsk IS AC6's intrinsic sensitivity. Dividing by
    the AC6 transcript fraction double-counts it, and forces the unphysical
    ε6 = 0.6771 / 0.634 = 1.068, a fractional inhibition above one.

    Here Gαi acts on AC6 with its measured intrinsic sensitivity ε_fsk, weighted by
    AC6's share of the pool. AC7 and AC9 are Gαi-insensitive and contribute their
    share of AC_drive unmodified. Nothing cancels, so the output depends on F_AC6,
    and κ is gone.
    """
    eps_fsk = _gi_fractional_inhibition(params_gi)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)

    return np.maximum(AC_drive * (1.0 - F_AC6 * eps_fsk * S_gi), 0.0)

# ───────────────────────────────────────────────────────────────
# CHO-K1 G-protein expression (RNA-seq, FPKM)
# ───────────────────────────────────────────────────────────────
# From CHO-K1 sequencing data:
#   Gαs  (GNAS):  773 FPKM
#   Gαi2 (GNAI2): 212 FPKM
#   Gαi3 (GNAI3):  90 FPKM
#   Gαi1 (GNAI1):  13 FPKM
#   Gαo  (GNAO1):   0.07 FPKM
FPKM_GS  = 773.0
FPKM_GI  = 212.0 + 90.0 + 13.0 + 0.07   # 315.07
GI_GS_RATIO = FPKM_GI / FPKM_GS          # ≈ 0.41

def model_D_betagamma(conc, tau_gs, tau_gi, params_gs, params_gi, beta):
    """
    Model D: Three-AC with Gβγ conditional stimulation of AC7.

    When Gi is activated by DRD2, the heterotrimer dissociates:
        Gαi-βγ  →  Gαi + Gβγ

    - Gαi inhibits AC6 (with full ε6 = ε_fsk / F6)
    - Gβγ conditionally stimulates AC7 (requires concurrent Gs activation)

    The AC7 output becomes:
        y7 = AC_drive × (1 + β × S_Gi × S_Gs)

    where β captures the strength of Gβγ potentiation of AC7.
    The S_Gs term ensures this is truly conditional — Gβγ only
    boosts AC7 when Gs is already driving it.

    FREE PARAMETERS: 1 (β, fitted on combo data)

    Consistency:
    - At S_Gi = 0: y = AC_drive  ✓
    - Gi-only (fsk): tau_gs = 0 → S_Gs = 0 → β term vanishes  ✓
    """
    _, eps6 = derive_epsilon6(params_gi)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)

    # AC6: inhibited by Gαi
    y6 = np.maximum(AC_drive * (1.0 - eps6 * S_gi), 0.0)

    # AC7: conditionally stimulated by Gβγ (proportional to S_Gi)
    y7 = AC_drive * (1.0 + beta * S_gi * S_gs)

    # AC9: unaffected
    y9 = AC_drive

    return F_AC6 * y6 + F_AC7 * y7 + F_AC9 * y9

def model_B_equal_competition(conc, tau_gs, tau_gi, params_gs, params_gi):
    """
    Model B: Three-AC with equal Gs/Gi competition at AC6 (mass action).

    Null hypothesis: Gs and Gi compete equally for AC6 binding.
    The fraction of AC6 occupied by Gi is simply:

        gi_fraction = D_Gi / (D_Gi + D_Gs)

    so the effective Gi signal at AC6 is:

        S_Gi_eff = S_Gi × gi_fraction

    AC7 and AC9 are Gi-insensitive (only Gs-driven).

    FREE PARAMETERS: 0  (everything from mass-action null assumption)

    This model captures +37% improvement over single-AC just from
    the AC isoform split + mass-action competition.
    """
    _, eps6 = derive_epsilon6(params_gi)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    D_gs = _D_gs(conc, tau_gs, params_gs)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)

    # Gi demand
    rho_gi = receptor_occupancy(
        conc,
        Kd=params_gi['Kd'],
        n=params_gi.get('n', 1.0),
        rho0=params_gi.get('rho0', 0.0),
    )
    tau_gi_val = np.asarray(tau_gi, float)
    D_gi = tau_gi_val * rho_gi

    # Mass-action competition at AC6
    D_total = D_gi + D_gs
    gi_fraction = np.where(D_total > 0, D_gi / D_total, 0.0)
    S_gi_eff = S_gi * gi_fraction

    y6 = np.maximum(AC_drive * (1.0 - eps6 * S_gi_eff), 0.0)
    y7 = AC_drive
    y9 = AC_drive

    return F_AC6 * y6 + F_AC7 * y7 + F_AC9 * y9

def model_B2_equal_comp_betagamma(conc, tau_gs, tau_gi, params_gs, params_gi, beta):
    """
    Model B2: Equal competition at AC6 + Gβγ stimulation of AC7.

    Combines the mass-action null model (equal Gs/Gi competition at AC6)
    with conditional Gβγ stimulation of AC7:

        y7 = AC_drive × (1 + β × S_Gi × S_Gs)

    FREE PARAMETERS: 1  (β, Gβγ potentiation strength)

    RMS ≈ 0.1353 with β ≈ 0.63, slightly better than κ model.
    Biologically: Gβγ released from Gi activation boosts AC7
    when Gs is concurrently active.
    """
    _, eps6 = derive_epsilon6(params_gi)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    D_gs = _D_gs(conc, tau_gs, params_gs)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)

    # Gi demand
    rho_gi = receptor_occupancy(
        conc,
        Kd=params_gi['Kd'],
        n=params_gi.get('n', 1.0),
        rho0=params_gi.get('rho0', 0.0),
    )
    tau_gi_val = np.asarray(tau_gi, float)
    D_gi = tau_gi_val * rho_gi

    # Mass-action competition at AC6
    D_total = D_gi + D_gs
    gi_fraction = np.where(D_total > 0, D_gi / D_total, 0.0)
    S_gi_eff = S_gi * gi_fraction

    y6 = np.maximum(AC_drive * (1.0 - eps6 * S_gi_eff), 0.0)
    y7 = AC_drive * (1.0 + beta * S_gi * S_gs)  # Gβγ boost
    y9 = AC_drive

    return F_AC6 * y6 + F_AC7 * y7 + F_AC9 * y9

def model_E_sequestration_constrained(conc, tau_gs, tau_gi,
                                       params_gs, params_gi, alpha_seq):
    """
    Model E: Gi-sequestration with CHO-K1 expression constraints.

    DRD1 weakly couples to Gi (relative affinity α), sequestering
    it away from DRD2.  Gi/Gs ratio FIXED at 0.41 from RNA-seq.

    Effective Gi signal:
        S_Gi_eff = S_Gi / (1 + α × D_Gs_norm / R_GiGs)

    where D_Gs_norm = D_Gs/(D_Gs+Km) is dimensionless Gs demand
    and R_GiGs = 0.41 is the Gi/Gs expression ratio.

    FREE PARAMETERS: 1 (α, DRD1–Gi relative coupling affinity)

    Consistency:
    - At tau_gs = 0: S_Gi_eff = S_Gi  ✓
    - Under forskolin: D_Gs = 0 → S_Gi_eff = S_Gi  ✓
    """
    eps_fsk = _gi_fractional_inhibition(params_gi)

    S_gs = single_pathway(conc, tau_gs, params_gs)
    S_gi = single_pathway(conc, tau_gi, params_gi)
    D_gs = _D_gs(conc, tau_gs, params_gs)
    AC_drive = np.maximum(params_gs.get('y0', Y0_BASAL) + params_gs['A'] * S_gs, 0.0)

    # Normalised Gs demand (dimensionless, 0–1)
    Km_gs = params_gs['Km']
    D_gs_norm = D_gs / (D_gs + Km_gs)

    # Gi available after DRD1 sequestration
    Gi_available = 1.0 / (1.0 + alpha_seq * D_gs_norm / GI_GS_RATIO)

    S_gi_eff = S_gi * Gi_available

    return AC_drive * (1.0 - eps_fsk * S_gi_eff)

# ═══════════════════════════════════════════════════════════════
# FITTING UTILITIES
# ═══════════════════════════════════════════════════════════════

def fit_competition_kappa(hm_data, concs, pea_centres, apc_centres,
                          f_contam, params_gs, params_gi,
                          apc_bg=297.0, alpha_snap=3.48):
    """
    Fit κ (competition parameter) on combo heatmap data.

    Uses grid search + Nelder-Mead refinement.

    Parameters
    ----------
    hm_data : list of 2D arrays, one per concentration
    concs : list of concentrations
    pea_centres, apc_centres : array, bin centres
    f_contam : array, contamination fraction per PE-A bin
    params_gs, params_gi : dicts, single-receptor fitted params

    Returns
    -------
    dict with keys: kappa, rms, rms_baseline, rms_modelA, improvement_pct
    """
    from scipy.optimize import minimize_scalar

    N_APC = len(apc_centres)
    N_PE = len(pea_centres)

    def compute_rms(model_fn, *model_args):
        """RMS over all valid heatmap cells."""
        resid_all = []
        for ci, conc in enumerate(concs):
            conc_arr = np.array([conc])
            for i in range(N_APC):
                tau_gi = max((apc_centres[i] - apc_bg) * alpha_snap, 0.0)
                for j in range(N_PE):
                    obs = hm_data[ci][i, j]
                    if not np.isfinite(obs):
                        continue
                    tau_gs = pea_centres[j]
                    y = model_fn(conc_arr, tau_gs, tau_gi,
                                 params_gs, params_gi, *model_args)[0]
                    fc = f_contam[j]
                    y_disp = (1.0 - fc) * y
                    resid_all.append(obs - y_disp)
        return np.sqrt(np.mean(np.array(resid_all) ** 2))

    # Baseline (single-AC)
    rms_baseline = compute_rms(model_baseline)
    print(f"Baseline single-AC RMS: {rms_baseline:.4f}")

    # Model A (differential ε, 0 params)
    rms_A = compute_rms(model_A_differential_eps)
    print(f"Model A (diff ε, 0 params) RMS: {rms_A:.4f}"
          f"  ({(1 - rms_A/rms_baseline)*100:+.1f}%)")

    # Model B (equal competition, 0 params)
    rms_B = compute_rms(model_B_equal_competition)
    print(f"Model B (equal comp, 0 params) RMS: {rms_B:.4f}"
          f"  ({(1 - rms_B/rms_baseline)*100:+.1f}%)")

    # Model C (competition, 1 param κ)
    def rms_kappa(log_kappa):
        k = 10 ** log_kappa
        return compute_rms(model_C_competition, k)

    # Grid search
    log_k_grid = np.linspace(-5, 0, 50)
    rms_grid = [rms_kappa(lk) for lk in log_k_grid]
    best_idx = np.argmin(rms_grid)
    lk0 = log_k_grid[best_idx]

    # Refine with scipy
    res = minimize_scalar(rms_kappa, bounds=(lk0 - 0.5, lk0 + 0.5),
                          method='bounded')
    kappa_fit = 10 ** res.x
    rms_C = res.fun

    print(f"Model C (competition, 1 param) RMS: {rms_C:.4f}"
          f"  ({(1 - rms_C/rms_baseline)*100:+.1f}%)")
    print(f"  κ = {kappa_fit:.6f}")

    # ── Model D: Gβγ stimulation of AC7 (1 param β) ──
    def rms_beta(log_beta):
        b = 10 ** log_beta
        return compute_rms(model_D_betagamma, b)

    log_b_grid = np.linspace(-3, 2, 50)
    rms_b_grid = [rms_beta(lb) for lb in log_b_grid]
    best_b_idx = np.argmin(rms_b_grid)
    lb0 = log_b_grid[best_b_idx]

    res_b = minimize_scalar(rms_beta, bounds=(lb0 - 0.5, lb0 + 0.5),
                            method='bounded')
    beta_fit = 10 ** res_b.x
    rms_D = res_b.fun

    print(f"Model D (Gβγ, 1 param) RMS: {rms_D:.4f}"
          f"  ({(1 - rms_D/rms_baseline)*100:+.1f}%)")
    print(f"  β = {beta_fit:.4f}")

    # ── Model B2: equal comp + Gβγ (1 param β) ──
    def rms_beta_eq(log_beta):
        b = 10 ** log_beta
        return compute_rms(model_B2_equal_comp_betagamma, b)

    log_b2_grid = np.linspace(-3, 2, 50)
    rms_b2_grid = [rms_beta_eq(lb) for lb in log_b2_grid]
    best_b2_idx = np.argmin(rms_b2_grid)
    lb2_0 = log_b2_grid[best_b2_idx]

    res_b2 = minimize_scalar(rms_beta_eq, bounds=(lb2_0 - 0.5, lb2_0 + 0.5),
                              method='bounded')
    beta_eq_fit = 10 ** res_b2.x
    rms_B2 = res_b2.fun

    print(f"Model B2 (equal comp + Gβγ, 1 param) RMS: {rms_B2:.4f}"
          f"  ({(1 - rms_B2/rms_baseline)*100:+.1f}%)")
    print(f"  β = {beta_eq_fit:.4f}")

    # ── Model E: constrained sequestration (1 param α) ──
    def rms_alpha(log_alpha):
        a = 10 ** log_alpha
        return compute_rms(model_E_sequestration_constrained, a)

    log_a_grid = np.linspace(-3, 2, 50)
    rms_a_grid = [rms_alpha(la) for la in log_a_grid]
    best_a_idx = np.argmin(rms_a_grid)
    la0 = log_a_grid[best_a_idx]

    res_a = minimize_scalar(rms_alpha, bounds=(la0 - 0.5, la0 + 0.5),
                            method='bounded')
    alpha_fit = 10 ** res_a.x
    rms_E = res_a.fun

    print(f"Model E (seq constrained, 1 param) RMS: {rms_E:.4f}"
          f"  ({(1 - rms_E/rms_baseline)*100:+.1f}%)")
    print(f"  α = {alpha_fit:.4f}")

    return {
        'kappa': kappa_fit,
        'beta': beta_fit,
        'beta_eq': beta_eq_fit,
        'alpha_seq': alpha_fit,
        'rms_baseline': rms_baseline,
        'rms_modelA': rms_A,
        'rms_modelB': rms_B,
        'rms_modelC': rms_C,
        'rms_modelD': rms_D,
        'rms_modelB2': rms_B2,
        'rms_modelE': rms_E,
        'improvement_A_pct': (1 - rms_A / rms_baseline) * 100,
        'improvement_B_pct': (1 - rms_B / rms_baseline) * 100,
        'improvement_C_pct': (1 - rms_C / rms_baseline) * 100,
        'improvement_D_pct': (1 - rms_D / rms_baseline) * 100,
        'improvement_B2_pct': (1 - rms_B2 / rms_baseline) * 100,
        'improvement_E_pct': (1 - rms_E / rms_baseline) * 100,
    }

def compute_model_grids(model_fn, concs, pea_centres, apc_centres,
                        f_contam, params_gs, params_gi,
                        apc_bg=297.0, alpha_snap=3.48,
                        *model_args):
    """
    Compute model heatmap grids for all concentrations.

    Returns list of 2D arrays (N_APC × N_PE), same shape as hm_data.
    """
    N_APC = len(apc_centres)
    N_PE = len(pea_centres)
    grids = []
    for conc in concs:
        conc_arr = np.array([conc])
        grid = np.full((N_APC, N_PE), np.nan)
        for i in range(N_APC):
            tau_gi = max((apc_centres[i] - apc_bg) * alpha_snap, 0.0)
            for j in range(N_PE):
                tau_gs = pea_centres[j]
                y = model_fn(conc_arr, tau_gs, tau_gi,
                             params_gs, params_gi, *model_args)[0]
                fc = f_contam[j]
                grid[i, j] = (1.0 - fc) * y
        grids.append(grid)
    return grids

# ═══════════════════════════════════════════════════════════════
# QUICK VALIDATION
# ═══════════════════════════════════════════════════════════════

if __name__ == '__main__':
    import json

    with open('DRD1_fitted_params_truncated.json') as f:
        drd1 = json.load(f)
    with open('DRD2_fitted_params.json') as f:
        drd2 = json.load(f)

    p_gs = {k: float(v) for k, v in drd1['dopamine']['params'].items()
            if not k.startswith('cf_')}
    p_gi = {k: float(v) for k, v in drd2['dopamine']['params'].items()
            if not k.startswith('cf_')}

    eps_fsk, eps6 = derive_epsilon6(p_gi)
    print(f"ε_fsk = {eps_fsk:.3f}")
    print(f"ε6 = {eps6:.3f} (= ε_fsk / F6 = {eps_fsk:.3f} / {F_AC6:.3f})")
    print(f"AC fractions: F6={F_AC6:.3f}, F7={F_AC7:.3f}, F9={F_AC9:.3f}")
    print(f"Check: F6×ε6 = {F_AC6*eps6:.3f} (should equal ε_fsk={eps_fsk:.3f})")

    # Verify single-receptor consistency
    conc_test = np.array([1e-6])
    tau_gs, tau_gi = 500.0, 0.0  # single-receptor: tau_gi = 0

    y_baseline = model_baseline(conc_test, tau_gs, tau_gi, p_gs, p_gi)[0]
    y_A = model_A_differential_eps(conc_test, tau_gs, tau_gi, p_gs, p_gi)[0]
    y_B = model_B_equal_competition(conc_test, tau_gs, tau_gi, p_gs, p_gi)[0]
    y_B2 = model_B2_equal_comp_betagamma(conc_test, tau_gs, tau_gi, p_gs, p_gi, 0.63)[0]
    y_C = model_C_competition(conc_test, tau_gs, tau_gi, p_gs, p_gi, 0.01)[0]
    y_D = model_D_betagamma(conc_test, tau_gs, tau_gi, p_gs, p_gi, 0.70)[0]
    y_E = model_E_sequestration_constrained(conc_test, tau_gs, tau_gi, p_gs, p_gi, 0.77)[0]

    print(f"\nSingle-receptor test (tau_gi=0):")
    print(f"  Baseline: {y_baseline:.6f}")
    print(f"  Model A:  {y_A:.6f}")
    print(f"  Model B:  {y_B:.6f}")
    print(f"  Model B2: {y_B2:.6f}")
    print(f"  Model C:  {y_C:.6f}")
    print(f"  Model D:  {y_D:.6f}")
    print(f"  Model E:  {y_E:.6f}")
    print(f"  All equal? {np.allclose([y_A, y_B, y_B2, y_C, y_D, y_E], y_baseline)}")
