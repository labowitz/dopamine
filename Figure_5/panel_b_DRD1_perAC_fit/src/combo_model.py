"""
Minimal combo model: DRD1 (Gs) + DRD2 (Gi) co-expression.

Assumptions
-----------
1. **Independent G-protein pools.**  Gs and Gi are separate molecular
   species — activating one does not deplete the other.  Each pathway
   has its own saturation curve S(D) = D^m / (D^m + Km^m).

2. **Additive contributions at adenylyl cyclase.**  The net cAMP
   production is a linear superposition of a basal rate, a Gs-driven
   activation term, and a Gi-driven inhibition term:

       y = y0_basal + A_Gs × S_Gs(D_Gs) + A_Gi × S_Gi(D_Gi)

   where A_Gs > 0 (Gs increases cAMP) and A_Gi < 0 (Gi decreases cAMP).

3. **Demand D = τ × ρ(conc)** for each receptor independently:

       ρ(conc) = ρ0 + (1 − ρ0) × conc^n / (conc^n + Kd^n)

   τ is the measured surface expression (PE-A for HALO, APC-A × α for SNAP).

4. **Normalization.** Both pathways are fitted on the same Cit/KO ratio
   scale with shared normalization (bg_global, denom).  The A values
   are directly comparable.

5. **No forskolin in combo experiments.**
   y0_basal ≈ 0.1 (true basal cAMP, same as DRD1-only y0).
   DRD1 (Gs) provides the cAMP that DRD2 (Gi) can then inhibit.
   The effective baseline at a given expression level includes
   constitutive activity from both receptors via rho0.

6. **Non-negativity.** cAMP cannot go below zero.  When the additive
   model predicts y < 0, we clamp to 0.

7. **No cross-talk.** SKF activates only DRD1, quinpirole activates
   only DRD2, dopamine activates both (with different Kd).
"""

import numpy as np
import json

# ═══════════════════════════════════════════════════════════════════════
# LOAD FITTED PARAMETERS
# ═══════════════════════════════════════════════════════════════════════

def load_single_receptor_params(json_path):
    """Load fitted params from a *_fitted_params.json file."""
    with open(json_path) as f:
        data = json.load(f)
    raw = data.get("dopamine", {}).get("params", {})
    return {k: float(v) for k, v in raw.items() if not k.startswith("cf_")}

def load_params():
    """Load DRD1 and DRD2 fitted parameters."""
    p_gs = load_single_receptor_params("DRD1_fitted_params.json")
    p_gi = load_single_receptor_params("DRD2_fitted_params.json")
    return p_gs, p_gi

# ═══════════════════════════════════════════════════════════════════════
# CORE FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════

def receptor_occupancy(conc, Kd, n=1.0, rho0=0.0):
    """
    Fractional receptor occupancy including constitutive activity.

        ρ(conc) = ρ0 + (1 − ρ0) × conc^n / (conc^n + Kd^n)

    Parameters
    ----------
    conc : array-like, concentration in M
    Kd   : equilibrium dissociation constant (M)
    n    : Hill coefficient
    rho0 : constitutive activity fraction (0–1)

    Returns
    -------
    rho : array, same shape as conc
    """
    conc = np.asarray(conc, dtype=float)
    conc_n = np.power(np.maximum(conc, 0), n)
    Kd_n = Kd ** n
    agonist_occ = np.where(conc > 0, conc_n / (conc_n + Kd_n), 0.0)
    return rho0 + (1.0 - rho0) * agonist_occ

def transducer(D, Km, m=1.0, Gpool=1.0):
    """
    Saturating transducer function (G-protein pool output).

        S(D) = Gpool × D^m / (D^m + Km^m)

    Parameters
    ----------
    D     : array, effective demand = τ × ρ
    Km    : half-maximal demand
    m     : cooperativity exponent
    Gpool : available G-protein pool (1.0 = full)

    Returns
    -------
    S : array, transducer output in [0, Gpool]
    """
    D = np.asarray(D, dtype=float)
    if m == 1.0:
        return Gpool * D / (D + Km)
    D_m = np.power(np.maximum(D, 0), m)
    Km_m = Km ** m
    return Gpool * D_m / (D_m + Km_m)

def single_pathway(conc, tau, params, Gpool=1.0):
    """
    Compute the transducer output S for a single receptor pathway.

    Does NOT add y0 or multiply by A — returns just S(D) ∈ [0, 1].

    Parameters
    ----------
    conc   : array, agonist concentration (M)
    tau    : scalar or array, receptor expression level
    params : dict with keys {Kd, n, Km, m, rho0}
    Gpool  : effective G-protein pool fraction

    Returns
    -------
    S : array, transducer output
    """
    rho = receptor_occupancy(conc, Kd=params["Kd"],
                             n=params.get("n", 1.0),
                             rho0=params.get("rho0", 0.0))
    D = np.asarray(tau, dtype=float) * rho
    return transducer(D, Km=params["Km"],
                      m=params.get("m", 1.0),
                      Gpool=Gpool)

# ═══════════════════════════════════════════════════════════════════════
# COMBO MODEL
# ═══════════════════════════════════════════════════════════════════════

# True basal cAMP (no forskolin, no agonist, no receptor activity).
# Taken from DRD1-only fit (measured without forskolin).
Y0_BASAL = 0.098

def _gi_fractional_inhibition(params_gi):
    """
    Derive the maximal fractional inhibition ε_Gi from the forskolin fit.

    In the DRD2 forskolin experiment:
        y = y0_fsk + A_Gi × S_Gi
    At full Gi activation (S_Gi=1):
        y_min = y0_fsk + A_Gi
    So the fraction of AC activity that Gi can inhibit is:
        ε = |A_Gi| / y0_fsk

    Returns ε ∈ (0, 1).
    """
    y0_fsk = params_gi["y0"]    # forskolin-elevated baseline
    A_gi = params_gi["A"]       # negative
    eps = min(abs(A_gi) / y0_fsk, 0.99)   # cap at 99%
    return eps

def combo_basal(tau_gs, tau_gi, params_gs, params_gi, y0_basal=Y0_BASAL,
                Gpool_gs=1.0, Gpool_gi=1.0, model="multiplicative"):
    """
    Effective baseline cAMP at zero agonist for given expression levels.

    model = "multiplicative" (default):
        y = (y0_basal + A_Gs × S_Gs) × (1 − ε_Gi × S_Gi)
    model = "additive":
        y = y0_basal + A_Gs × S_Gs + A_Gi × S_Gi   (clamped ≥ 0)

    At typical expression levels, constitutive contributions are small
    (rho0_Gs ≈ 0.003, rho0_Gi ≈ 0.01), so the effective baseline is
    barely different from y0_basal.
    """
    conc_zero = np.array([0.0])
    S_gs = single_pathway(conc_zero, tau_gs, params_gs, Gpool=Gpool_gs)
    S_gi = single_pathway(conc_zero, tau_gi, params_gi, Gpool=Gpool_gi)
    A_gs = params_gs["A"]

    if model == "multiplicative":
        eps_gi = _gi_fractional_inhibition(params_gi)
        y_ac = y0_basal + A_gs * S_gs   # total AC drive (basal + Gs)
        y = np.maximum(y_ac, 0.0) * (1.0 - eps_gi * S_gi)
    else:  # additive
        A_gi = params_gi["A"]
        y = np.maximum(y0_basal + A_gs * S_gs + A_gi * S_gi, 0.0)

    return float(y.ravel()[0])

def combo_predict(conc_gs, conc_gi, tau_gs, tau_gi,
                  params_gs, params_gi, y0_basal=Y0_BASAL,
                  Gpool_gs=1.0, Gpool_gi=1.0, model="multiplicative"):
    """
    Combo model for DRD1 (Gs) + DRD2 (Gi), no forskolin.

    Two model modes:

    **"multiplicative"** (default, physically motivated):
        y = (y0_basal + A_Gs × S_Gs) × (1 − ε_Gi × S_Gi)

      Gi acts as a fractional inhibitor of total AC activity (basal + Gs).
      ε_Gi = |A_Gi|/y0_fsk ≈ 0.92 (derived from forskolin fit).
      This means Gi can inhibit up to ~92% of whatever AC drive is present.

    **"additive"** (simple linear superposition):
        y = max(0, y0_basal + A_Gs × S_Gs + A_Gi × S_Gi)

      Problem: A_Gi was calibrated vs forskolin (~0.8), so it massively
      overshoots in the no-forskolin context (drives y below 0).

    Parameters
    ----------
    conc_gs, conc_gi : array, agonist concentrations (M)
    tau_gs, tau_gi : scalar, receptor expression levels
    params_gs, params_gi : dicts with fitted parameters
    y0_basal : float, true basal cAMP (no forskolin)
    Gpool_gs, Gpool_gi : float, G-protein pool fractions
    model : str, "multiplicative" or "additive"

    Returns
    -------
    y : array, predicted normalised cAMP (≥ 0)
    """
    S_gs = single_pathway(conc_gs, tau_gs, params_gs, Gpool=Gpool_gs)
    S_gi = single_pathway(conc_gi, tau_gi, params_gi, Gpool=Gpool_gi)

    A_gs = params_gs["A"]

    if model == "multiplicative":
        eps_gi = _gi_fractional_inhibition(params_gi)
        y_ac = np.maximum(y0_basal + A_gs * S_gs, 0.0)  # total AC drive
        y = y_ac * (1.0 - eps_gi * S_gi)
    else:  # additive
        A_gi = params_gi["A"]
        y = y0_basal + A_gs * S_gs + A_gi * S_gi

    return np.maximum(y, 0.0)

def combo_dopamine_curve(conc_da, tau_gs, tau_gi,
                         params_gs, params_gi, y0_basal=Y0_BASAL,
                         Gpool_gs=1.0, Gpool_gi=1.0,
                         model="multiplicative"):
    """
    Dopamine dose-response for co-expressed DRD1 + DRD2 (no forskolin).

    Dopamine activates BOTH receptors (different Kd):
    - DRD1: Kd ≈ 2.4 µM (low affinity)
    - DRD2: Kd ≈ 0.26 µM (high affinity)

    At low [DA]: DRD2 dominates → Gi inhibition → cAMP decreases
    At high [DA]: DRD1 kicks in → Gs activation → cAMP rebounds

    This should produce a characteristic "dip-and-rebound" curve.
    """
    return combo_predict(conc_da, conc_da, tau_gs, tau_gi,
                         params_gs, params_gi, y0_basal,
                         Gpool_gs, Gpool_gi, model=model)

def combo_independent_agonists(conc_skf, conc_quin, tau_gs, tau_gi,
                               params_gs, params_gi, y0_basal=Y0_BASAL,
                               Kd_skf=None, Kd_quin=None,
                               model="multiplicative"):
    """
    SKF (DRD1-selective) + quinpirole (DRD2-selective) combo (no forskolin).

    These agonists are truly independent — no cross-reactivity.
    Optionally override Kd with agonist-specific values.
    """
    p_gs = dict(params_gs)
    p_gi = dict(params_gi)
    if Kd_skf is not None:
        p_gs["Kd"] = Kd_skf
    if Kd_quin is not None:
        p_gi["Kd"] = Kd_quin
    return combo_predict(conc_skf, conc_quin, tau_gs, tau_gi,
                         p_gs, p_gi, y0_basal, model=model)

# ═══════════════════════════════════════════════════════════════════════
# VISUALIZATION
# ═══════════════════════════════════════════════════════════════════════

def plot_combo_dopamine(params_gs, params_gi, y0_basal=Y0_BASAL,
                        tau_gs_values=None, tau_gi_values=None,
                        Gpool_gs=1.0, Gpool_gi=1.0,
                        conc_range=(-10, -3.5), n_points=300,
                        model="multiplicative"):
    """
    Plot predicted dopamine dose-response for combo cells (no forskolin).

    Focus on LOW DRD1 expression (non-saturating sensor regime) and
    a range of DRD2 expression levels.

    Returns fig with two panels: left = combo curves, right = single-receptor ref.
    """
    import matplotlib.pyplot as plt

    if tau_gs_values is None:
        # Focus on LOW DRD1 PE-A (non-saturating regime)
        Km_gs = params_gs["Km"]
        tau_gs_values = [Km_gs * 0.1, Km_gs * 0.3, Km_gs]
    if tau_gi_values is None:
        Km_gi = params_gi["Km"]
        tau_gi_values = [Km_gi * 0.3, Km_gi, Km_gi * 3]

    conc = np.logspace(conc_range[0], conc_range[1], n_points)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    # ── Left panel: combo curves ──
    gi_colors = ["#2196F3", "#FF9800", "#F44336"]  # blue, orange, red
    gs_styles = ["-", "--", ":"]
    gs_labels = ["low", "med", "high"]

    for j, tau_gi in enumerate(tau_gi_values):
        for i, tau_gs in enumerate(tau_gs_values):
            y = combo_dopamine_curve(conc, tau_gs, tau_gi,
                                     params_gs, params_gi, y0_basal,
                                     Gpool_gs, Gpool_gi, model=model)
            label = f"DRD1={tau_gs:.0f}, DRD2={tau_gi:.0f}"
            ax1.plot(conc * 1e9, y, linestyle=gs_styles[i],
                     color=gi_colors[j], linewidth=1.5, label=label)

    ax1.set_xscale("log")
    ax1.set_xlabel("Dopamine (nM)", fontsize=12)
    ax1.set_ylabel("Normalized cAMP", fontsize=12)
    eps_str = f"ε_Gi={_gi_fractional_inhibition(params_gi):.2f}" if model == "multiplicative" else ""
    ax1.set_title(f"Combo ({model}) {eps_str}", fontsize=12)
    ax1.legend(fontsize=6, loc="best", ncol=2)
    ax1.grid(True, alpha=0.3)
    ax1.axhline(y0_basal, color="gray", linewidth=0.5, linestyle=":")
    ax1.set_ylim(bottom=-0.02)

    # ── Right panel: single-receptor reference ──
    tau_gs_med = tau_gs_values[1]
    tau_gi_med = tau_gi_values[1]

    # DRD1 only at different expression levels
    for i, tau_gs in enumerate(tau_gs_values):
        S_gs = single_pathway(conc, tau_gs, params_gs, Gpool_gs)
        y_gs = np.maximum(y0_basal + params_gs["A"] * S_gs, 0.0)
        ax2.plot(conc * 1e9, y_gs, linestyle=gs_styles[i],
                 color="#4CAF50", linewidth=1.5,
                 label=f"DRD1 only (τ={tau_gs:.0f})")

    # DRD2-only reference (without forskolin → crushes to ~0)
    S_gi = single_pathway(conc, tau_gi_med, params_gi, Gpool_gi)
    if model == "multiplicative":
        eps_gi = _gi_fractional_inhibition(params_gi)
        y_gi = np.maximum(y0_basal * (1.0 - eps_gi * S_gi), 0.0)
    else:
        y_gi = np.maximum(y0_basal + params_gi["A"] * S_gi, 0.0)
    ax2.plot(conc * 1e9, y_gi, "k--", linewidth=1.5, alpha=0.5,
             label=f"DRD2 only (τ={tau_gi_med:.0f})")

    ax2.set_xscale("log")
    ax2.set_xlabel("Dopamine (nM)", fontsize=12)
    ax2.set_ylabel("Normalized cAMP", fontsize=12)
    ax2.set_title("Single-receptor reference (no forskolin)", fontsize=12)
    ax2.legend(fontsize=7, loc="best")
    ax2.grid(True, alpha=0.3)
    ax2.axhline(y0_basal, color="gray", linewidth=0.5, linestyle=":")
    ax2.set_ylim(bottom=-0.02)

    plt.tight_layout()
    return fig, (ax1, ax2)

def plot_combo_heatmap(params_gs, params_gi, y0_basal=Y0_BASAL,
                       tau_gs_range=(1, 200), tau_gi_range=(100, 10000),
                       conc_da=1e-6, n_grid=100, ax=None,
                       model="multiplicative"):
    """
    Heatmap of cAMP response vs DRD1 and DRD2 expression at fixed [DA].

    Shows the "tug-of-war" between Gs and Gi as expression varies.
    """
    import matplotlib.pyplot as plt

    tau_gs_arr = np.logspace(np.log10(tau_gs_range[0]),
                             np.log10(tau_gs_range[1]), n_grid)
    tau_gi_arr = np.logspace(np.log10(tau_gi_range[0]),
                             np.log10(tau_gi_range[1]), n_grid)

    Y = np.zeros((n_grid, n_grid))
    for i, tgi in enumerate(tau_gi_arr):
        for j, tgs in enumerate(tau_gs_arr):
            Y[i, j] = combo_dopamine_curve(
                np.array([conc_da]), tgs, tgi,
                params_gs, params_gi, y0_basal,
                model=model)[0]

    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 6))
    else:
        fig = ax.figure

    im = ax.pcolormesh(tau_gs_arr, tau_gi_arr, Y,
                        cmap="RdBu_r", shading="auto")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("DRD1 expression τ_Gs (PE-A)", fontsize=11)
    ax.set_ylabel("DRD2 expression τ_Gi (PE-A)", fontsize=11)
    ax.set_title(f"cAMP at [DA]={conc_da*1e6:.0f} µM ({model}, no fsk)",
                 fontsize=12)
    plt.colorbar(im, ax=ax, label="Normalized cAMP")

    plt.tight_layout()
    return fig, ax

# ═══════════════════════════════════════════════════════════════════════
# QUICK TEST
# ═══════════════════════════════════════════════════════════════════════

if __name__ == "__main__":
    p_gs, p_gi = load_params()

    print("DRD1 (Gs) params:")
    for k in ["Kd", "n", "Km", "A", "y0", "rho0", "m"]:
        v = p_gs.get(k, "?")
        print(f"  {k}: {v}")

    print("\nDRD2 (Gi) params:")
    for k in ["Kd", "n", "Km", "A", "y0", "rho0", "m"]:
        v = p_gi.get(k, "?")
        print(f"  {k}: {v}")

    # Gi fractional inhibition derived from forskolin fit
    eps_gi = _gi_fractional_inhibition(p_gi)
    print(f"\nε_Gi (fractional AC inhibition from fsk fit): {eps_gi:.3f}")
    print(f"  = |A_Gi|/y0_fsk = {abs(p_gi['A']):.3f}/{p_gi['y0']:.3f}")

    # Predict at a few dopamine concentrations
    conc_test = np.array([0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4])

    # Low DRD1 expression (non-saturating sensor regime)
    tau_gs = p_gs["Km"] * 0.3  # sub-Km: avoids sensor saturation
    tau_gi = p_gi["Km"]        # DRD2 at half-max expression

    y0 = Y0_BASAL
    print(f"\n--- NO FORSKOLIN (y0_basal = {y0:.3f}) ---")
    print(f"τ_Gs = {tau_gs:.0f} (low DRD1), τ_Gi = {tau_gi:.0f}")

    for mod in ["multiplicative", "additive"]:
        y_combo = combo_dopamine_curve(conc_test, tau_gs, tau_gi,
                                        p_gs, p_gi, y0, model=mod)
        y_eff = combo_basal(tau_gs, tau_gi, p_gs, p_gi, y0, model=mod)
        print(f"\n  [{mod.upper()}]  (eff. baseline={y_eff:.4f})")
        print(f"  {'[DA] nM':>10s}  {'Combo':>8s}")
        print("  " + "-" * 22)
        for c, yc in zip(conc_test, y_combo):
            print(f"  {c*1e9:>10.0f}  {yc:>8.4f}")
