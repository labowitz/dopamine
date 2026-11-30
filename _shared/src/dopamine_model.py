"""
dopamine_model.py — Operational model for single-receptor dose-response fitting.

Implements a Black-Leff-style operational model with explicit G-protein pool
saturation to fit dopamine receptor dose-response data as a function of both
ligand concentration and receptor expression level.

Model overview
--------------
    Occupancy:     ρ = [DA]^n / ([DA]^n + Kd^n)
    Demand:        D = τ × ρ
    Pool output:   S = Gpool × D / (D + Km)
    Measurement:   y = y₀ + A × S

Where τ is the measured receptor surface expression (PE-A), and all other
parameters are fitted.  See `operational_model()` docstring for details.

Typical usage
-------------
    from dopamine_model import (
        extract_dose_response,
        plot_dose_response,
        fit_single_receptor,
        plot_fit_overlay,
    )

    # 1. Aggregate data with error bars
    df = extract_dose_response("data/flow_cytometry/", receptor="DRD1")

    # 2. Visualise raw data
    plot_dose_response(df, save_path="Fig3d_DRD1_data")

    # 3. Fit model
    result = fit_single_receptor(df)
    print(result["params"])

    # 4. Overlay model curves on data
    plot_fit_overlay(df, result, save_path="Fig3d_DRD1_fit")
"""

import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

# Use scipy when available (user's machine); fall back to a bundled
# Nelder-Mead minimiser when running in a restricted VM.
try:
    from scipy.optimize import least_squares as _scipy_least_squares
    _HAS_SCIPY = True
except ImportError:
    _HAS_SCIPY = False

from dopamine_pipeline import compute_bin_edges, build_binned_df

# ───────────────────────────────────────────────────────────────────────
# RC settings — Affinity Designer 2 compatible vector output
# ───────────────────────────────────────────────────────────────────────
_MODEL_RC = {
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
}

# ═══════════════════════════════════════════════════════════════════════
# 1. DATA AGGREGATION
# ═══════════════════════════════════════════════════════════════════════

def extract_dose_response(
    npy_dir: str,
    *,
    receptor: str = "DRD1",
    tag: str = "HALO",
    ligand: str = "dopamine",
    ptx: bool = False,
    sirna: bool = False,
    forskolin: str = "0",
    n_bins: int = 10,
    pct_lo: float = 2.0,
    pct_hi: float = 95.0,
    min_cells: int = 200,
    verbose: bool = True,
) -> pd.DataFrame:
    """
    Aggregate single-cell data into dose-response curves with error bars.

    Bins cells into *n_bins* absolute PE-A expression bins (shared across
    all replicates via compute_bin_edges), then computes the mean ± SEM of
    the per-replicate ratio medians at each (concentration × expression bin).

    Parameters
    ----------
    npy_dir : str
        Path to the directory of .npy files.
    receptor, tag, ligand : str
        Filter to a single receptor condition.
    ptx, sirna : bool
        Include pertussis-toxin or siRNA-treated files.
    n_bins : int
        Number of expression bins (default 10 for decile-like resolution).
    pct_lo, pct_hi : float
        Percentile range for bin-edge calculation.
    min_cells : int
        Minimum cells per bin × concentration × replicate; bins with fewer
        are dropped from that replicate's contribution.
    verbose : bool
        Print progress.

    Returns
    -------
    pd.DataFrame with columns:
        conc            : float, dopamine concentration (M)
        bin_id          : int, expression bin index (0 = lowest)
        expr_center     : float, geometric-mean PE-A of bin edges (channel units)
        expr_median     : float, median PE-A across replicates (channel units)
        response_mean   : float, mean of replicate medians (Cit/KO ratio)
        response_sem    : float, SEM across replicates
        n_reps          : int, number of replicates contributing
        response_per_rep: list[float], individual replicate medians (for plots)
    """
    # ── File filter ────────────────────────────────────────────────────
    _fsk_set = {forskolin} if isinstance(forskolin, str) else set(forskolin)

    def _filt(meta):
        return (
            meta["receptor_1"] == receptor
            and meta["receptor_2"] == "None"
            and meta["tag_1"] == tag
            and meta["ligand"] == ligand
            and meta["ptx"] == ptx
            and meta["sirna"] == sirna
            and meta.get("forskolin", "0") in _fsk_set
        )

    # ── Compute shared bin edges across all replicates ─────────────────
    edges = compute_bin_edges(
        npy_dir, channel="PE-A",
        n_bins=n_bins, pct_lo=pct_lo, pct_hi=pct_hi,
        spacing="log", file_filter=_filt, verbose=verbose,
    )

    # ── Per-file binned summaries ──────────────────────────────────────
    raw = build_binned_df(
        npy_dir, bin_edges=edges, bin_channel="PE-A",
        file_filter=_filt, verbose=verbose,
    )

    if raw.empty:
        print("No data returned — check receptor/tag/ligand filter.")
        return pd.DataFrame()

    # ── Identify replicate column ──────────────────────────────────────
    # build_binned_df inherits metadata columns including 'date'.
    # Use 'date' as the replicate identifier (matching the pipeline convention).
    raw["replicate"] = raw["date"].astype(str)

    # Drop bin × conc × replicate entries with too few cells
    raw = raw[raw["n_cells"] >= min_cells].copy()

    # ── Aggregate: mean ± SEM of replicate medians ─────────────────────
    group = raw.groupby(["concentration", "expression_bin"])

    agg = group.agg(
        response_mean  = ("ratio_median", "mean"),
        response_sem   = ("ratio_median", "sem"),
        n_reps         = ("ratio_median", "count"),
        expr_center    = ("expression_center", "first"),
        expr_median    = ("expression_median", "median"),
        response_list  = ("ratio_median", list),
    ).reset_index()

    # ── Rename for clarity ─────────────────────────────────────────────
    agg = agg.rename(columns={
        "concentration": "conc",
        "expression_bin": "bin_id",
        "response_list": "response_per_rep",
    })

    # ── Drop bins where only 1 replicate survived (SEM undefined) ──────
    agg = agg[agg["n_reps"] >= 2].copy()

    # ── Bootstrap 95 % CIs (percentile method) ────────────────────────
    # With only ~4 replicates, bootstrap CIs are more reliable than
    # SEM-based normal approximation.
    n_boot = 10_000
    rng = np.random.default_rng(42)
    ci_lo, ci_hi = [], []
    for _, row in agg.iterrows():
        vals = np.array(row["response_per_rep"], dtype=float)
        if len(vals) < 2:
            ci_lo.append(np.nan); ci_hi.append(np.nan)
            continue
        boot_means = np.array([
            rng.choice(vals, size=len(vals), replace=True).mean()
            for _ in range(n_boot)
        ])
        ci_lo.append(float(np.percentile(boot_means, 2.5)))
        ci_hi.append(float(np.percentile(boot_means, 97.5)))
    agg["ci_lo"] = ci_lo
    agg["ci_hi"] = ci_hi

    if verbose:
        print(f"\nextract_dose_response result:")
        print(f"  Expression bins:  {agg['bin_id'].nunique()}")
        print(f"  Concentrations:   {agg['conc'].nunique()}")
        print(f"  Replicates range: {agg['n_reps'].min()}–{agg['n_reps'].max()}")
        print(f"  Total data points: {len(agg)}")

    return agg

# ═══════════════════════════════════════════════════════════════════════
# 1b. BACKGROUND & NORMALIZATION
# ═══════════════════════════════════════════════════════════════════════

def _compute_per_date_background(
    npy_dir: str,
    pe_a_threshold: float = 660.0,
    gate_thresh: float = 1.0,
    verbose: bool = True,
) -> dict:
    """
    Compute per-date background Cit/KO ratio from None/None controls.

    Strategy:
      1. If a clean None/None file exists for a given date, use the median
         Cit/KO ratio across all cells below ``pe_a_threshold``.
      2. For dates without None/None controls, use the median Cit/KO ratio
         of cells with PE-A < ``pe_a_threshold`` from any receptor file at
         0 nM dopamine (these cells are autofluorescent with no real receptor,
         so their response is equivalent to untransfected background).

    Returns
    -------
    dict[str, float] : {date_str: background_ratio}
    """
    import glob as _glob
    from dopamine_pipeline import parse_filename, _extract_channels

    files = sorted(_glob.glob(os.path.join(npy_dir, "**", "*.npy"), recursive=True))

    # Pass 1: collect None/None clean files per date
    none_bg = {}
    for fp in files:
        meta = parse_filename(fp)
        if meta is None:
            continue
        if (meta["receptor_1"] == "None" and meta["receptor_2"] == "None"
                and not meta["ptx"] and meta.get("forskolin", "0") == "0"):
            try:
                cit_g, ko_g, ratio, renamed = _extract_channels(fp, gate_thresh)
                pe_a = renamed.get("PE-A")
                if pe_a is None:
                    continue
                sel = pe_a < pe_a_threshold
                if sel.sum() > 50:
                    none_bg.setdefault(meta["date"], []).append(
                        float(np.median(ratio[sel]))
                    )
            except Exception:
                continue

    bg = {d: float(np.mean(vals)) for d, vals in none_bg.items()}

    # Pass 2: for dates without None/None, use low-PE-A cells at 0 nM as proxy
    all_dates = set()
    for fp in files:
        meta = parse_filename(fp)
        if meta and not meta.get("is_kinetic", False):
            all_dates.add(meta["date"])

    missing = all_dates - set(bg.keys())
    if missing:
        proxy_bg = {d: [] for d in missing}
        for fp in files:
            meta = parse_filename(fp)
            if meta is None or meta["date"] not in missing:
                continue
            if meta["concentration"] != 0 or meta["ligand"] != "dopamine":
                continue
            if meta["ptx"] or meta["sirna"]:
                continue
            # Only use single-receptor DRD1 files without forskolin
            # (DRD1 has the least constitutive activity at low PE-A)
            if meta.get("forskolin", "0") != "0":
                continue
            if meta["receptor_2"] != "None":
                continue
            if meta["receptor_1"] != "DRD1":
                continue
            try:
                cit_g, ko_g, ratio, renamed = _extract_channels(fp, gate_thresh)
                pe_a = renamed.get("PE-A")
                if pe_a is None:
                    continue
                sel = pe_a < pe_a_threshold
                if sel.sum() > 50:
                    proxy_bg[meta["date"]].append(float(np.median(ratio[sel])))
            except Exception:
                continue
        for d, vals in proxy_bg.items():
            if vals:
                bg[d] = float(np.mean(vals))

    if verbose:
        print("Per-date background (Cit/KO):")
        for d in sorted(bg):
            src = "None/None" if d in none_bg else "low-PE-A proxy"
            print(f"  {d}: {bg[d]:.2f}  ({src})")

    return bg

def compute_system_max(
    npy_dir: str,
    pe_a_threshold: float = 660.0,
    gate_thresh: float = 1.0,
    use_forskolin: bool = True,
    verbose: bool = True,
) -> float:
    """
    Compute the global system maximum (sensor ceiling).

    Strategy:
      - If ``use_forskolin`` and None/None + forskolin files exist,
        use their median Cit/KO as the receptor-independent ceiling.
      - Otherwise, take the maximum observed response across all
        DRD1 files at saturating [DA] in high-expression bins.

    Returns
    -------
    float : system ceiling (Cit/KO ratio)
    """
    import glob as _glob
    from dopamine_pipeline import parse_filename, _extract_channels

    files = sorted(_glob.glob(os.path.join(npy_dir, "**", "*.npy"), recursive=True))

    # Try forskolin None/None first
    if use_forskolin:
        fsk_vals = []
        for fp in files:
            meta = parse_filename(fp)
            if meta is None:
                continue
            if (meta["receptor_1"] == "None" and meta["receptor_2"] == "None"
                    and not meta["ptx"] and meta.get("forskolin", "0") != "0"):
                try:
                    cit_g, ko_g, ratio, _ = _extract_channels(fp, gate_thresh)
                    fsk_vals.append(float(np.median(ratio)))
                except Exception:
                    continue
        if fsk_vals:
            sys_max = float(np.mean(fsk_vals))
            if verbose:
                print(f"System max from forskolin None/None: {sys_max:.2f}"
                      f"  (n={len(fsk_vals)} files)")
            return sys_max

    # Fallback: max DRD1 at saturating DA, high expression
    max_vals = []
    for fp in files:
        meta = parse_filename(fp)
        if meta is None:
            continue
        if (meta["receptor_1"] in ("DRD1", "DRD5")
                and not meta["ptx"] and not meta["sirna"]
                and meta["concentration"] >= 1e-5):
            try:
                cit_g, ko_g, ratio, renamed = _extract_channels(fp, gate_thresh)
                pe_a = renamed.get("PE-A")
                if pe_a is None:
                    continue
                sel = pe_a > 3000  # high expression
                if sel.sum() > 100:
                    max_vals.append(float(np.median(ratio[sel])))
            except Exception:
                continue

    if max_vals:
        sys_max = float(np.percentile(max_vals, 90))  # robust: 90th pct
        if verbose:
            print(f"System max from DRD1 high-expr: {sys_max:.2f}"
                  f"  (90th pct of {len(max_vals)} files)")
        return sys_max

    raise ValueError("Could not compute system max — no suitable files found")

def extract_dose_response_normalized(
    npy_dir: str,
    *,
    receptor: str = "DRD1",
    tag: str = "HALO",
    ligand: str = "dopamine",
    ptx: bool = False,
    sirna: bool = False,
    forskolin: str = "0",
    n_bins: int = 10,
    pct_lo: float = 2.0,
    pct_hi: float = 95.0,
    min_cells: int = 200,
    pe_a_threshold: float = 660.0,
    bg_override: dict = None,
    sys_max_override: float = None,
    verbose: bool = True,
) -> tuple:
    """
    Extract dose-response with global normalization and PE-A thresholding.

    Normalization: y_norm = (signal - bg[date]) / (sys_max - bg_global)

    This normalizes per-replicate (before aggregation) so that:
      - y_norm ~ 0 at baseline (untransfected cells)
      - y_norm ~ 1 at the sensor ceiling (forskolin or max DRD1)

    Parameters
    ----------
    pe_a_threshold : float
        95th percentile of None/None PE-A distribution.  Only bins
        whose *center* exceeds this threshold are included.
    bg_override : dict, optional
        Pre-computed {date: bg_ratio} to skip re-computation.
    sys_max_override : float, optional
        Pre-computed system max to skip re-computation.

    Returns
    -------
    (df_norm, norm_info) where:
      df_norm : pd.DataFrame — same schema as extract_dose_response but
                with normalized response values
      norm_info : dict — {"bg": {date: val}, "sys_max": float,
                          "pe_a_threshold": float}
    """
    from dopamine_pipeline import _extract_channels

    # ── Step 1: compute background and system max ────────────────────
    bg = bg_override or _compute_per_date_background(
        npy_dir, pe_a_threshold=pe_a_threshold,
        verbose=verbose,
    )
    sys_max = sys_max_override or compute_system_max(
        npy_dir, pe_a_threshold=pe_a_threshold, verbose=verbose,
    )
    bg_global = float(np.mean(list(bg.values())))
    denom = sys_max - bg_global
    if denom <= 0:
        raise ValueError(f"sys_max ({sys_max:.2f}) <= bg_global ({bg_global:.2f})")

    if verbose:
        print(f"Normalization: bg_global={bg_global:.2f}, sys_max={sys_max:.2f}, "
              f"denom={denom:.2f}")

    # ── Step 2: build raw per-file binned data ───────────────────────
    _fsk_set = {forskolin} if isinstance(forskolin, str) else set(forskolin)

    def _filt(meta):
        return (
            meta["receptor_1"] == receptor
            and meta["receptor_2"] == "None"
            and meta["tag_1"] == tag
            and meta["ligand"] == ligand
            and meta["ptx"] == ptx
            and meta["sirna"] == sirna
            and meta.get("forskolin", "0") in _fsk_set
        )

    edges = compute_bin_edges(
        npy_dir, channel="PE-A",
        n_bins=n_bins, pct_lo=pct_lo, pct_hi=pct_hi,
        spacing="log", file_filter=_filt, verbose=verbose,
    )

    raw = build_binned_df(
        npy_dir, bin_edges=edges, bin_channel="PE-A",
        file_filter=_filt, verbose=verbose,
    )

    if raw.empty:
        print("No data returned — check receptor/tag/ligand/forskolin filter.")
        return pd.DataFrame(), {"bg": bg, "sys_max": sys_max}

    raw["replicate"] = raw["date"].astype(str)
    raw = raw[raw["n_cells"] >= min_cells].copy()

    # ── Step 3: normalize per-replicate BEFORE aggregation ───────────
    # Each replicate's ratio_median gets:  (val - bg[date]) / denom
    def _norm_row(row):
        date_bg = bg.get(row["date"], bg_global)
        return (row["ratio_median"] - date_bg) / denom

    raw["ratio_median_raw"] = raw["ratio_median"].copy()
    raw["ratio_median"] = raw.apply(_norm_row, axis=1)

    # ── Step 4: apply PE-A threshold — drop bins below threshold ─────
    raw = raw[raw["expression_center"] >= pe_a_threshold].copy()
    if raw.empty:
        print(f"No bins above PE-A threshold {pe_a_threshold:.0f}")
        return pd.DataFrame(), {"bg": bg, "sys_max": sys_max}

    # ── Step 5: aggregate exactly like extract_dose_response ─────────
    group = raw.groupby(["concentration", "expression_bin"])

    agg = group.agg(
        response_mean=("ratio_median", "mean"),
        response_sem=("ratio_median", "sem"),
        n_reps=("ratio_median", "count"),
        expr_center=("expression_center", "first"),
        expr_median=("expression_median", "median"),
        response_list=("ratio_median", list),
    ).reset_index()

    agg = agg.rename(columns={
        "concentration": "conc",
        "expression_bin": "bin_id",
        "response_list": "response_per_rep",
    })

    agg = agg[agg["n_reps"] >= 2].copy()

    # ── Bootstrap CIs on normalized values ───────────────────────────
    n_boot = 10_000
    rng = np.random.default_rng(42)
    ci_lo, ci_hi = [], []
    for _, row in agg.iterrows():
        vals = np.array(row["response_per_rep"], dtype=float)
        if len(vals) < 2:
            ci_lo.append(np.nan)
            ci_hi.append(np.nan)
            continue
        boot_means = np.array([
            rng.choice(vals, size=len(vals), replace=True).mean()
            for _ in range(n_boot)
        ])
        ci_lo.append(float(np.percentile(boot_means, 2.5)))
        ci_hi.append(float(np.percentile(boot_means, 97.5)))
    agg["ci_lo"] = ci_lo
    agg["ci_hi"] = ci_hi

    if verbose:
        bins_kept = sorted(agg["bin_id"].unique())
        centers = [agg.loc[agg["bin_id"] == b, "expr_center"].iloc[0]
                   for b in bins_kept]
        print(f"\nextract_dose_response_normalized result:")
        print(f"  PE-A threshold:   {pe_a_threshold:.0f}")
        print(f"  Expression bins:  {len(bins_kept)}  "
              f"(PE-A centers: {', '.join(f'{c:.0f}' for c in centers)})")
        print(f"  Concentrations:   {agg['conc'].nunique()}")
        print(f"  Replicates range: {agg['n_reps'].min()}-{agg['n_reps'].max()}")
        print(f"  Response range:   {agg['response_mean'].min():.3f} - "
              f"{agg['response_mean'].max():.3f}")

    # ── Step 6: estimate contamination fraction per bin ─────────────
    # Compare None/None and receptor PE-A distributions to compute the
    # fraction of autofluorescent (receptor-negative) cells in each bin.
    contam = _estimate_contamination(npy_dir, edges, receptor, tag,
                                     ligand, forskolin=forskolin,
                                     verbose=verbose)
    agg["contam_frac"] = agg["bin_id"].map(
        lambda b: contam.get(b, 0.0)
    )

    norm_info = {
        "bg": bg,
        "bg_global": bg_global,
        "sys_max": sys_max,
        "denom": denom,
        "pe_a_threshold": pe_a_threshold,
        "contam": contam,
        "bin_edges": edges,
    }
    return agg, norm_info

def _estimate_contamination(
    npy_dir: str,
    bin_edges: np.ndarray,
    receptor: str = "DRD1",
    tag: str = "HALO",
    ligand: str = "dopamine",
    forskolin: str = "0",
    verbose: bool = True,
) -> dict:
    """
    Estimate per-bin contamination fraction from autofluorescent cells.

    Uses the ratio of None/None to receptor PE-A distributions to compute
    what fraction of cells in each expression bin are truly receptor-negative.

    Returns dict[int, float] mapping bin_id → contamination fraction (0–1).
    """
    import glob as _glob
    from dopamine_pipeline import parse_filename

    files = sorted(_glob.glob(os.path.join(npy_dir, "**", "*.npy"), recursive=True))
    _fsk_set = {forskolin} if isinstance(forskolin, str) else set(forskolin)

    none_pe, rec_pe = [], []

    for fp in files:
        meta = parse_filename(fp)
        if meta is None:
            continue

        arr = np.load(fp, allow_pickle=True)
        if "FL10-A" not in arr.dtype.names:
            continue
        v = arr["FL10-A"]
        v = v[v > 1.0]

        # Collect None/None (clean)
        if (meta["receptor_1"] == "None" and meta["receptor_2"] == "None"
                and not meta["ptx"] and meta.get("forskolin", "0") == "0"):
            none_pe.append(v)
        # Collect receptor files
        elif (meta["receptor_1"] == receptor and meta["receptor_2"] == "None"
              and meta["tag_1"] == tag and meta["ligand"] == ligand
              and not meta["ptx"] and not meta["sirna"]
              and meta.get("forskolin", "0") in _fsk_set):
            rec_pe.append(v)

    if not none_pe or not rec_pe:
        if verbose:
            print("  Contamination: insufficient data, returning 0 for all bins")
        return {}

    none_pool = np.concatenate(none_pe)
    rec_pool = np.concatenate(rec_pe)

    none_counts = np.histogram(none_pool, bins=bin_edges)[0].astype(float)
    rec_counts = np.histogram(rec_pool, bins=bin_edges)[0].astype(float)

    none_frac = none_counts / none_counts.sum()
    rec_frac = rec_counts / rec_counts.sum()

    # Estimate alpha (untransfected fraction in receptor sample) from
    # low PE-A bins where virtually all cells are receptor-negative
    low_bins = [i for i in range(len(bin_edges) - 1)
                if np.sqrt(bin_edges[i] * bin_edges[i + 1]) < 100]
    if low_bins and all(none_frac[i] > 0 for i in low_bins):
        alpha = float(np.mean([rec_frac[i] / none_frac[i] for i in low_bins]))
    else:
        alpha = 0.15  # fallback estimate

    contam = {}
    for i in range(len(bin_edges) - 1):
        if rec_frac[i] > 0 and none_frac[i] > 0:
            f = min(alpha * none_frac[i] / rec_frac[i], 1.0)
        else:
            f = 0.0
        contam[i] = f

    if verbose:
        print(f"  Contamination (alpha={alpha:.3f}):")
        for i in range(len(bin_edges) - 1):
            center = np.sqrt(bin_edges[i] * bin_edges[i + 1])
            if center >= 200 and contam[i] > 0.001:
                print(f"    bin {i} (PE-A {center:.0f}): {contam[i]*100:.1f}%")

    return contam

# ═══════════════════════════════════════════════════════════════════════
# 2. MODEL DEFINITION
# ═══════════════════════════════════════════════════════════════════════

# Literature Kd values (nM) for dopamine — used as initial guesses.
KD_LITERATURE_NM = {
    "DRD1": 2356.0,
    "DRD5": 229.0,
    "DRD2": 257.0,
    "DRD3": 20.0,
    "DRD4": 8.0,
}

def operational_model(conc, tau, Kd, n, Km, A, y0, Gpool=1.0, rho0=0.0, m=1.0):
    """
    Black-Leff operational model with explicit G-protein pool saturation
    and constitutive (agonist-independent) receptor activity.

    This is a mechanistically motivated dose-response model that captures
    how the cAMP signal depends on *both* ligand concentration and receptor
    surface expression level.

    The model has four stages:

    1. **Receptor occupancy** (mass-action / Hill + constitutive):
           ρ = ρ₀ + (1 − ρ₀) × [DA]^n / ([DA]^n + Kd^n)
       Standard pharmacological occupancy plus a constitutive activity
       fraction ρ₀ that represents agonist-independent signalling.
       At high receptor expression levels, mass-action equilibrium
       shifts toward the active conformation, producing measurable
       basal signal even without ligand.  Kd is the equilibrium
       dissociation constant; n is the Hill slope (cooperativity).

    2. **Demand on the G-protein pool**:
           D = τ × ρ
       Each occupied receptor drives a demand proportional to the total
       surface expression τ (measured as PE-A fluorescence intensity).
       This linearly scales with the number of active receptors.

    3. **Pool-limited transduction** (saturating Michaelis–Menten):
           S = Gpool × D / (D + Km)
       The finite G-protein pool (Gpool) can only service a limited
       amount of receptor demand.  When demand D >> Km the output
       saturates at Gpool — regardless of how much more receptor is
       expressed.  This produces the characteristic "ceiling" seen at
       high expression levels and captures the experimental observation
       that adding more receptor beyond a threshold does not further
       increase cAMP output.

       Km sets the expression level at which half-maximal pool output
       is reached.  For the CHO cell system, where Gs dominates (RNA-seq
       FPKM ≈ 773 for Gnas), Gpool is fixed to 1.0 for baseline
       conditions and allowed to vary for siRNA knockdown.

    4. **Measurement mapping** (affine):
           y = y₀ + A × S
       Maps the unitless model output onto the observed Citrine/KO ratio
       (the ratiometric cAMP sensor readout).  y₀ is the baseline ratio
       at zero stimulation; A scales the saturated pool output to the
       experimentally observed dynamic range.

    Parameters
    ----------
    conc : float or array
        Dopamine concentration in M (molar).
    tau : float or array
        Receptor surface expression level (PE-A channel units).
    Kd : float
        Equilibrium dissociation constant (M).
    n : float
        Hill coefficient (slope factor).
    Km : float
        Pool saturation constant (PE-A units × occupancy).
        Controls the expression level at which signalling saturates.
    A : float
        Amplitude — scales pool output → Cit/KO ratio.
    y0 : float
        Baseline ratio at zero dopamine.
    Gpool : float
        Total G-protein pool capacity (default 1.0 for baseline;
        reduced for siRNA knockdown conditions).
    rho0 : float
        Constitutive activity fraction (0–1).  At [DA] = 0, a fraction
        ρ₀ of receptors are spontaneously active.  Default 0.0
        (no constitutive activity — original model behaviour).
        Typical fitted values for overexpressed GPCRs are 0.01–0.05.

    Returns
    -------
    y : float or array
        Predicted Cit/KO ratio.
    """
    conc = np.asarray(conc, dtype=float)
    tau  = np.asarray(tau,  dtype=float)

    # Occupancy with constitutive activity
    # ρ = ρ₀ + (1 − ρ₀) × [DA]^n / ([DA]^n + Kd^n)
    with np.errstate(divide="ignore", invalid="ignore"):
        conc_n = np.power(conc, n)
        Kd_n   = Kd ** n
        agonist_occ = np.where(conc > 0, conc_n / (conc_n + Kd_n), 0.0)
    rho = rho0 + (1.0 - rho0) * agonist_occ

    # Demand on G-protein pool
    D = tau * rho

    # Pool-limited output (Hill-like saturation with cooperativity m)
    # m = 1 reduces to standard Michaelis–Menten; m > 1 gives a steeper
    # transition between low- and high-expression regimes.
    if m == 1.0:
        S = Gpool * D / (D + Km)
    else:
        D_m = np.power(D, m)
        Km_m = Km ** m
        S = Gpool * D_m / (D_m + Km_m)

    # Measurement mapping
    y = y0 + A * S

    return y

# ═══════════════════════════════════════════════════════════════════════
# 3. FITTING
# ═══════════════════════════════════════════════════════════════════════

# Parameter names, initial values, and bounds for the operational model.
# These are sensible defaults for DRD1 + dopamine in CHO cells.
_DEFAULT_PARAM_SPEC = {
    #  name:  (initial,   lower,    upper)
    "Kd":     (2.4e-6,    1e-10,    1e-3),     # M  (literature ≈ 2.4 µM for DRD1)
    "n":      (1.0,       0.3,      4.0),       # Hill coefficient (ligand occupancy)
    "Km":     (500.0,     1.0,      1e7),        # PE-A × occupancy units
    "A":      (15.0,      0.1,      200.0),      # ratio units
    "y0":     (6.0,       0.0,      30.0),       # baseline ratio
    "rho0":   (0.01,      0.0,      0.5),        # constitutive activity fraction
    "m":      (1.5,       1.0,      5.0),        # pool cooperativity (Hill exponent)
    "Gpool":  (1.0,       0.0,      2.0),        # G-protein pool size (usually fixed)
}

# Order matters — must match how we pack/unpack parameter vectors.
# rho0 is included by default; m (pool cooperativity) is optional.
_PARAM_NAMES = ["Kd", "n", "Km", "A", "y0", "rho0"]

def _pack_params(param_dict):
    """Dict → vector in canonical order."""
    return np.array([param_dict[k] for k in _PARAM_NAMES], dtype=float)

def _unpack_params(vec):
    """Vector → dict."""
    return {k: float(v) for k, v in zip(_PARAM_NAMES, vec)}

def _residuals(param_vec, conc_arr, tau_arr, y_obs, y_sem):
    """
    Weighted residuals for least-squares fitting.

    Returns (y_obs − y_pred) / y_sem for each data point.
    """
    p = _unpack_params(param_vec)
    y_pred = operational_model(
        conc_arr, tau_arr,
        Kd=p["Kd"], n=p["n"], Km=p["Km"], A=p["A"], y0=p["y0"],
        rho0=p.get("rho0", 0.0),
    )
    return (y_obs - y_pred) / y_sem

def fit_single_receptor(
    df: pd.DataFrame,
    *,
    receptor: str = "DRD1",
    param_spec: dict = None,
    fix_Kd: bool = False,
    fit_KE: bool = False,
    fit_m: bool = False,
    fit_Gpool: bool = False,
    fit_contam: bool = False,
    min_bin: int = 0,
    Gpool: float = 1.0,
    contam_response: float = 0.0,
    n_bootstrap: int = 0,
    bootstrap_seed: int = 42,
    verbose: bool = True,
) -> dict:
    """
    Fit the operational model to dose-response × expression data.

    Performs a global weighted least-squares fit across all expression bins
    simultaneously.  The measured expression level τ (PE-A) varies across
    bins while model parameters are shared.

    Parameters
    ----------
    df : pd.DataFrame
        Output of extract_dose_response().
    receptor : str
        Used to look up literature Kd as initial guess (or fixed value).
    param_spec : dict, optional
        Override default initial values / bounds.
        Format: {"Kd": (init, lo, hi), "n": (init, lo, hi), ...}
    fix_Kd : bool
        If True, clamp Kd to the literature binding-assay value
        (from KD_LITERATURE_NM) and remove it from the fitted
        parameter vector.  This constrains the model and makes the
        remaining parameters (Km, n) more identifiable.
    fit_KE : bool
        If True, add KE (intrinsic coupling efficiency) as a fitted
        parameter that scales τ: τ_eff = KE × PE-A.  Only meaningful
        when fix_Kd is True; otherwise KE is degenerate with Km.
    min_bin : int
        Exclude expression bins below this index from the fit (default 0,
        i.e. use all bins).  Low-expression bins often have poor
        signal-to-noise and can distort global parameter estimates.
    Gpool : float
        G-protein pool size (fixed, not fitted). Default 1.0 for
        baseline; reduce for siRNA conditions.
    verbose : bool
        Print fit summary.

    Returns
    -------
    dict with keys:
        params      : dict, fitted parameter values (includes Kd even if fixed)
        stderr      : dict, parameter standard errors
        residuals   : np.ndarray, weighted residuals
        chi2        : float, sum of squared weighted residuals
        reduced_chi2: float, chi2 / degrees of freedom
        r_squared   : float, R² on the unweighted data
        n_points    : int, number of data points
        n_params    : int, number of *fitted* parameters
        Gpool       : float, the fixed pool value used
        kd_fixed    : bool, whether Kd was held constant
    """
    spec = dict(_DEFAULT_PARAM_SPEC)
    if param_spec:
        spec.update(param_spec)

    # ── Determine which parameters are fitted ───────────────────────
    # Start from the canonical five: Kd, n, Km, A, y0
    fit_names = list(_PARAM_NAMES)       # mutable copy

    # Fixed Kd — clamp to literature value
    fixed_Kd_val = None
    if fix_Kd:
        if receptor in KD_LITERATURE_NM:
            fixed_Kd_val = KD_LITERATURE_NM[receptor] * 1e-9   # nM → M
        elif "Kd" in (param_spec or {}):
            fixed_Kd_val = param_spec["Kd"][0]                  # use provided
        else:
            raise ValueError(
                f"fix_Kd=True but no literature Kd for '{receptor}'. "
                "Pass param_spec with a Kd entry.")
        fit_names.remove("Kd")
    else:
        # Use literature Kd as initial guess only
        if receptor in KD_LITERATURE_NM and "Kd" not in (param_spec or {}):
            lit_kd_m = KD_LITERATURE_NM[receptor] * 1e-9
            spec["Kd"] = (lit_kd_m, spec["Kd"][1], spec["Kd"][2])

    # Optional coupling-efficiency parameter
    if fit_KE:
        spec["KE"] = spec.get("KE", (1.0, 0.001, 100.0))
        fit_names.append("KE")

    # Optional pool cooperativity (Hill exponent on pool step)
    if fit_m:
        fit_names.append("m")

    # Optional free G-protein pool size
    if fit_Gpool:
        fit_names.append("Gpool")

    x0        = np.array([spec[k][0] for k in fit_names])
    bounds_lo = np.array([spec[k][1] for k in fit_names])
    bounds_hi = np.array([spec[k][2] for k in fit_names])

    # ── Filter bins ─────────────────────────────────────────────────────
    fit_df = df[df["bin_id"] >= min_bin].copy() if min_bin > 0 else df

    # ── Prepare data vectors ───────────────────────────────────────────
    conc_arr = fit_df["conc"].values.astype(float)
    tau_arr  = fit_df["expr_median"].values.astype(float)
    y_obs    = fit_df["response_mean"].values.astype(float)
    y_sem    = fit_df["response_sem"].values.astype(float)

    # Contamination fraction per data point (0 if column absent)
    if "contam_frac" in fit_df.columns:
        contam_arr = fit_df["contam_frac"].values.astype(float)
    else:
        contam_arr = np.zeros_like(y_obs)

    # ── Per-bin contamination correction (fit_contam) ──────────────────
    # When fit_contam=True, add one free parameter per bin that has
    # histogram-estimated contamination > 1%.  The parameter replaces the
    # fixed histogram fraction with a fitted "effective contamination"
    # that absorbs all sources of non-signaling cells (autofluorescent,
    # internalised receptor, dim expressors, etc.).
    _contam_bin_ids = []       # ordered list of bin IDs being fitted
    _contam_idx_map = {}       # bin_id → index into contam param subvector
    _contam_data_mask = {}     # bin_id → boolean mask over data points
    if fit_contam:
        _CONTAM_THRESH = 0.01  # only fit bins with > 1% estimated contam
        for bid in sorted(fit_df["bin_id"].unique()):
            hist_f = float(contam_arr[fit_df["bin_id"].values == bid][0])
            if hist_f > _CONTAM_THRESH:
                idx = len(_contam_bin_ids)
                _contam_bin_ids.append(bid)
                _contam_idx_map[bid] = idx
                _contam_data_mask[bid] = (fit_df["bin_id"].values == bid)
                pname = f"cf_{bid}"
                fit_names.append(pname)
                # Init at histogram estimate; bounds [0, min(1, 2×hist)]
                x0 = np.append(x0, hist_f)
                bounds_lo = np.append(bounds_lo, 0.0)
                bounds_hi = np.append(bounds_hi, min(1.0, max(hist_f * 3.0, 0.05)))
        if verbose and _contam_bin_ids:
            print(f"  fit_contam: fitting {len(_contam_bin_ids)} bin(s): "
                  f"{_contam_bin_ids}")

    # Guard against zero SEM
    y_sem = np.where(y_sem > 0, y_sem, np.nanmedian(y_sem))

    n_pts = len(y_obs)
    n_par = len(fit_names)

    # ── Helper: vector → full model kwargs ─────────────────────────────
    def _vec_to_kwargs(pvec):
        """Unpack the fitted vector into operational_model keyword args."""
        pdict = {k: float(v) for k, v in zip(fit_names, pvec)}
        Kd = fixed_Kd_val if fix_Kd else pdict["Kd"]
        KE = pdict.get("KE", 1.0)
        _Gpool = pdict["Gpool"] if fit_Gpool else Gpool
        return dict(
            Kd=Kd, n=pdict["n"], Km=pdict["Km"],
            A=pdict["A"], y0=pdict["y0"], Gpool=_Gpool,
            rho0=pdict.get("rho0", 0.0),
            m=pdict.get("m", 1.0),
        ), KE

    def _get_contam_arr(pvec):
        """Return per-point contamination, using fitted values when available."""
        if not _contam_bin_ids:
            return contam_arr
        pdict = {k: float(v) for k, v in zip(fit_names, pvec)}
        c = contam_arr.copy()
        for bid in _contam_bin_ids:
            mask = _contam_data_mask[bid]
            c[mask] = pdict[f"cf_{bid}"]
        return c

    def _predict(pvec):
        kw, KE = _vec_to_kwargs(pvec)
        y_model = operational_model(conc_arr, tau_arr * KE, **kw)
        c = _get_contam_arr(pvec)
        # Apply contamination correction: observed = (1-f)*model + f*contam_bg
        # contam_response = 0.0 for Gs (DRD1: unstimulated bg ≈ 0)
        # contam_response ≈ 1.0 for Gi+forskolin (DRD2: forskolin-stimulated bg ≈ 1)
        return (1.0 - c) * y_model + c * contam_response

    def _weighted_resid(pvec):
        return (y_obs - _predict(pvec)) / y_sem

    def _chi2_scalar(pvec):
        r = _weighted_resid(pvec)
        return float(np.sum(r ** 2))

    # ── Fit (scipy if available; else bounded Nelder-Mead) ─────────────
    if _HAS_SCIPY:
        lsq = _scipy_least_squares(
            _weighted_resid, x0,
            bounds=(bounds_lo, bounds_hi),
            method="trf",
            loss="soft_l1",
            max_nfev=10_000,
            verbose=0,
        )
        best_x = lsq.x
        converged = lsq.success

        # Standard errors from Jacobian covariance
        J = lsq.jac
        try:
            cov = np.linalg.inv(J.T @ J)
            stderr = {k: float(np.sqrt(max(cov[i, i], 0.0)))
                      for i, k in enumerate(fit_names)}
        except np.linalg.LinAlgError:
            stderr = {k: np.nan for k in fit_names}
    else:
        # Pure-numpy bounded Nelder-Mead with logit transform.
        def _to_internal(p):
            eps = 1e-12
            frac = (p - bounds_lo) / (bounds_hi - bounds_lo)
            frac = np.clip(frac, eps, 1 - eps)
            return np.log(frac / (1 - frac))

        def _to_external(u):
            frac = 1.0 / (1.0 + np.exp(-u))
            return bounds_lo + frac * (bounds_hi - bounds_lo)

        def _cost_internal(u):
            return _chi2_scalar(_to_external(u))

        # Multi-start grid over key parameters to avoid local minima.
        # When Kd is fixed, sweep Km/n; otherwise sweep Kd/n.
        # Always include rho0 starts if it's being fitted.
        if fix_Kd:
            grid_axes = {
                "Km": [10, 100, 500, 2000],
                "n":  [0.7, 1.0, 1.5],
            }
        else:
            grid_axes = {
                "Kd": [1e-8, 1e-7, 1e-6, 5e-6],
                "n":  [0.7, 1.0, 1.5],
            }
        if "rho0" in fit_names:
            grid_axes["rho0"] = [0.001, 0.01, 0.05]
        if "m" in fit_names:
            grid_axes["m"] = [1.0, 1.5, 2.5]
        if "Gpool" in fit_names:
            grid_axes["Gpool"] = [0.01, 0.1, 0.5, 1.0]

        # Build all grid combinations
        from itertools import product as _product
        grid_keys = list(grid_axes.keys())
        grid_combos = list(_product(*[grid_axes[k] for k in grid_keys]))

        best_cost = np.inf
        best_result = (_to_internal(x0), False)

        for combo in grid_combos:
            trial_x0 = x0.copy()
            for k, v in zip(grid_keys, combo):
                if k in fit_names:
                    trial_x0[fit_names.index(k)] = v
            trial_u0 = _to_internal(trial_x0)
            xr, conv = _nelder_mead(
                _cost_internal, trial_u0,
                maxiter=20_000, tol=1e-10,
            )
            cost = _cost_internal(xr)
            if cost < best_cost:
                best_cost = cost
                best_result = (xr, conv)

        best_x, converged = _to_external(best_result[0]), best_result[1]

        # Refine winner with tighter tolerance
        xr2, conv2 = _nelder_mead(
            _cost_internal, _to_internal(best_x),
            maxiter=20_000, tol=1e-12,
        )
        refined_x = _to_external(xr2)
        if _chi2_scalar(refined_x) < _chi2_scalar(best_x):
            best_x = refined_x
            if conv2:
                converged = True

        # Numerical standard errors (finite-difference Hessian)
        stderr = _numerical_stderr(
            _chi2_scalar, best_x, y_sem, n_pts, n_par,
            param_names=fit_names,
        )

    # ── Assemble full parameter dict (always includes Kd) ──────────────
    fitted = {k: float(v) for k, v in zip(fit_names, best_x)}
    if fix_Kd:
        fitted["Kd"] = fixed_Kd_val
        stderr["Kd"] = 0.0          # no uncertainty — it's fixed

    # ── Goodness of fit ────────────────────────────────────────────────
    y_pred = _predict(best_x)
    ss_res = np.sum((y_obs - y_pred) ** 2)
    ss_tot = np.sum((y_obs - y_obs.mean()) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan

    w_resid = _weighted_resid(best_x)
    chi2 = float(np.sum(w_resid ** 2))
    dof  = n_pts - n_par
    rchi2 = chi2 / dof if dof > 0 else np.nan

    if verbose:
        backend = "scipy.least_squares" if _HAS_SCIPY else "Nelder-Mead (numpy)"
        mode = "Kd fixed" if fix_Kd else "Kd fitted"
        print(f"\n{'=' * 60}")
        _gp_display = fitted.get("Gpool", Gpool)
        _gp_label = "fitted" if fit_Gpool else "fixed"
        print(f"Fit result ({receptor}, Gpool={_gp_display:.3f} [{_gp_label}], {mode})  [{backend}]")
        print("=" * 60)
        # Always print Kd first
        kd_val = fitted["Kd"]
        kd_se  = stderr["Kd"]
        if fix_Kd:
            print(f"  Kd = {kd_val*1e9:.0f} nM  [FIXED from literature]")
        elif kd_val > 1e-6:
            print(f"  Kd = {kd_val*1e6:.3f} ± {kd_se*1e6:.3f} µM")
        else:
            print(f"  Kd = {kd_val*1e9:.1f} ± {kd_se*1e9:.1f} nM")
        # Remaining fitted params (skip per-bin contam params for cleaner output)
        for k in fit_names:
            if k == "Kd" or k.startswith("cf_"):
                continue
            val, se = fitted[k], stderr[k]
            print(f"  {k:4s} = {val:.4f} ± {se:.4f}")
        # Per-bin contamination summary (if fitted)
        if fit_contam and _contam_bin_ids:
            print("  ── Per-bin contamination (fitted vs histogram) ──")
            for bid in _contam_bin_ids:
                pname = f"cf_{bid}"
                hist_f = float(contam_arr[fit_df["bin_id"].values == bid][0])
                fit_f = fitted[pname]
                center = fit_df.loc[fit_df["bin_id"] == bid, "expr_center"].iloc[0]
                print(f"    bin {bid} (PE-A {center:.0f}): "
                      f"{fit_f:.3f} (was {hist_f:.3f}, "
                      f"Δ={fit_f - hist_f:+.3f})")
        print(f"  R²           = {r2:.4f}")
        print(f"  χ²/dof       = {rchi2:.2f}  ({n_pts} pts, {n_par} fitted)")
        print(f"  Converged:     {converged}")
        print("=" * 60)

    # ── Bootstrap parameter CIs (optional) ────────────────────────────
    param_ci = {}
    boot_params = {}
    if n_bootstrap > 0:
        if verbose:
            print(f"\nBootstrapping {n_bootstrap} iterations...")

        rng = np.random.default_rng(bootstrap_seed)
        resid_raw = y_obs - y_pred          # unweighted residuals

        # Storage for bootstrapped parameter values
        boot_collector = {k: [] for k in fit_names}

        # Fast single-start refit function (warm-started from best_x)
        def _refit_bootstrap(y_boot):
            """Quick refit on synthetic data y_boot."""
            # Override the closure's y_obs with y_boot via a wrapper
            def _boot_resid(pvec):
                kw, KE = _vec_to_kwargs(pvec)
                y_m = operational_model(conc_arr, tau_arr * KE, **kw)
                c = _get_contam_arr(pvec)
                y_p = (1.0 - c) * y_m + c * contam_response
                return (y_boot - y_p) / y_sem

            def _boot_chi2(pvec):
                r = _boot_resid(pvec)
                return float(np.sum(r ** 2))

            if _HAS_SCIPY:
                try:
                    res = _scipy_least_squares(
                        _boot_resid, best_x,
                        bounds=(bounds_lo, bounds_hi),
                        method="trf", loss="soft_l1",
                        max_nfev=5_000, verbose=0,
                    )
                    return res.x if res.success else None
                except Exception:
                    return None
            else:
                # Nelder-Mead with logit transform (warm-started)
                def _to_internal_b(p):
                    eps = 1e-12
                    frac = (p - bounds_lo) / (bounds_hi - bounds_lo)
                    frac = np.clip(frac, eps, 1 - eps)
                    return np.log(frac / (1 - frac))

                def _to_external_b(u):
                    with np.errstate(over="ignore"):
                        frac = 1.0 / (1.0 + np.exp(-u))
                    return bounds_lo + frac * (bounds_hi - bounds_lo)

                def _cost_b(u):
                    return _boot_chi2(_to_external_b(u))

                try:
                    xr, _ = _nelder_mead(
                        _cost_b, _to_internal_b(best_x),
                        maxiter=10_000, tol=1e-9,
                    )
                    return _to_external_b(xr)
                except Exception:
                    return None

        n_success = 0
        for i in range(n_bootstrap):
            # Residual resampling: y_boot = y_pred + shuffled residuals
            boot_resid = rng.choice(resid_raw, size=len(resid_raw), replace=True)
            y_boot = y_pred + boot_resid

            bx = _refit_bootstrap(y_boot)
            if bx is not None:
                n_success += 1
                bdict = {k: float(v) for k, v in zip(fit_names, bx)}
                for k in fit_names:
                    boot_collector[k].append(bdict[k])

        if verbose:
            print(f"  {n_success}/{n_bootstrap} converged")

        # Compute 95% percentile CIs
        for k in fit_names:
            vals = np.array(boot_collector[k])
            if len(vals) >= 10:
                param_ci[k] = (
                    float(np.percentile(vals, 2.5)),
                    float(np.percentile(vals, 97.5)),
                )
                boot_params[k] = vals.tolist()
            else:
                param_ci[k] = (np.nan, np.nan)
                boot_params[k] = []

        if fix_Kd:
            param_ci["Kd"] = (fixed_Kd_val, fixed_Kd_val)
            boot_params["Kd"] = []

        if verbose:
            print("  95% Bootstrap CIs:")
            for k in (["Kd"] + [kk for kk in fit_names if kk != "Kd"]):
                lo, hi = param_ci.get(k, (np.nan, np.nan))
                if k == "Kd" and fix_Kd:
                    print(f"    {k:4s}: [{lo*1e9:.0f}, {hi*1e9:.0f}] nM  [FIXED]")
                else:
                    print(f"    {k:4s}: [{lo:.4f}, {hi:.4f}]")

    return {
        "params": fitted,
        "stderr": stderr,
        "param_ci": param_ci,
        "boot_params": boot_params,
        "residuals": w_resid,
        "chi2": chi2,
        "reduced_chi2": rchi2,
        "r_squared": r2,
        "n_points": n_pts,
        "n_params": n_par,
        "Gpool": fitted.get("Gpool", Gpool),
        "Gpool_fitted": fit_Gpool,
        "kd_fixed": fix_Kd,
        "contam_response": contam_response,
        "n_bootstrap": n_bootstrap,
        "fit_contam": fit_contam,
        "contam_fitted": {bid: fitted.get(f"cf_{bid}", contam_arr[fit_df["bin_id"].values == bid][0])
                          for bid in sorted(fit_df["bin_id"].unique())
                          } if fit_contam else {},
    }

# ── Fallback optimiser (no scipy) ─────────────────────────────────────

def _nelder_mead(func, x0, maxiter=20_000, tol=1e-10):
    """
    Minimal Nelder-Mead simplex optimiser — pure numpy.

    Returns (best_x, converged).
    """
    n = len(x0)
    # Standard coefficients
    alpha, gamma, rho, sigma = 1.0, 2.0, 0.5, 0.5

    # Initial simplex: x0 + perturbations
    simplex = np.empty((n + 1, n))
    simplex[0] = x0
    for i in range(n):
        p = x0.copy()
        p[i] += 0.05 * abs(p[i]) if abs(p[i]) > 1e-8 else 0.05
        simplex[i + 1] = p

    f_vals = np.array([func(v) for v in simplex])

    for iteration in range(maxiter):
        # Sort
        order = np.argsort(f_vals)
        simplex = simplex[order]
        f_vals = f_vals[order]

        # Convergence check
        if np.max(np.abs(f_vals - f_vals[0])) < tol:
            return simplex[0], True

        # Centroid (excluding worst)
        centroid = simplex[:-1].mean(axis=0)

        # Reflection
        xr = centroid + alpha * (centroid - simplex[-1])
        fr = func(xr)

        if f_vals[0] <= fr < f_vals[-2]:
            simplex[-1] = xr
            f_vals[-1] = fr
            continue

        # Expansion
        if fr < f_vals[0]:
            xe = centroid + gamma * (xr - centroid)
            fe = func(xe)
            if fe < fr:
                simplex[-1] = xe
                f_vals[-1] = fe
            else:
                simplex[-1] = xr
                f_vals[-1] = fr
            continue

        # Contraction
        xc = centroid + rho * (simplex[-1] - centroid)
        fc = func(xc)
        if fc < f_vals[-1]:
            simplex[-1] = xc
            f_vals[-1] = fc
            continue

        # Shrink
        for i in range(1, n + 1):
            simplex[i] = simplex[0] + sigma * (simplex[i] - simplex[0])
            f_vals[i] = func(simplex[i])

    return simplex[np.argmin(f_vals)], False

def _numerical_stderr(cost_func, x_opt, y_sem, n_pts, n_par,
                      param_names=None):
    """
    Approximate parameter standard errors via finite-difference Hessian.

    Computes the diagonal of (H/2)^{-1} where H is the Hessian of χ²,
    then takes sqrt to get standard errors.

    Parameters
    ----------
    param_names : list[str] or None
        Names for each element of x_opt.  Defaults to _PARAM_NAMES
        (for backward compatibility) but should be explicitly passed
        when the fitted set differs (e.g. fix_Kd or fit_KE modes).
    """
    if param_names is None:
        param_names = _PARAM_NAMES
    n = len(x_opt)
    hess_diag = np.zeros(n)
    f0 = cost_func(x_opt)

    for i in range(n):
        h = max(abs(x_opt[i]) * 1e-5, 1e-12)
        x_plus = x_opt.copy();  x_plus[i] += h
        x_minus = x_opt.copy(); x_minus[i] -= h
        fp = cost_func(x_plus)
        fm = cost_func(x_minus)
        hess_diag[i] = (fp - 2 * f0 + fm) / (h * h)

    stderr = {}
    for i, k in enumerate(param_names):
        if hess_diag[i] > 0:
            # For χ² minimisation: variance ≈ 2 / H_ii
            stderr[k] = float(np.sqrt(2.0 / hess_diag[i]))
        else:
            stderr[k] = np.nan
    return stderr

# ═══════════════════════════════════════════════════════════════════════
# 4. VISUALISATION
# ═══════════════════════════════════════════════════════════════════════

def _log_conc_axis(ax, conc_vals, zero_pos=None):
    """
    Set up a log-scale x-axis with 0 nM shown as a special tick.

    Returns the x-position used for 0 nM so callers can plot there.
    """
    real = conc_vals[conc_vals > 0]
    if zero_pos is None:
        zero_pos = real.min() / 10.0 if len(real) else 1e-12

    ax.set_xscale("log")

    ticks = [zero_pos] + list(real) if np.any(conc_vals <= 0) else list(real)
    labels = []
    if np.any(conc_vals <= 0):
        labels.append("0")
    for c in real:
        labels.append(r"$10^{%d}$" % int(np.floor(np.log10(c))))

    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    ax.minorticks_off()
    # Tight x-limits: half a decade of padding on each side
    ax.set_xlim(left=zero_pos * 0.5, right=real.max() * 3.0)
    return zero_pos

def plot_dose_response(
    df: pd.DataFrame,
    *,
    min_bin: int = 2,
    cmap_name: str = "viridis",
    figsize: tuple = (6, 4.5),
    title: str = None,
    ylabel: str = "cAMP signal (Cit/KO ratio)",
    use_bootstrap: bool = True,
    save_path: str = None,
):
    """
    Plot dose-response curves with error bars, one per expression bin.

    Parameters
    ----------
    df : pd.DataFrame
        Output of extract_dose_response().
    min_bin : int
        Skip the *min_bin* lowest expression bins (default 2).
        Set to 0 to show all bins.
    cmap_name : str
        Colormap for expression bins (default viridis).
    figsize : tuple
        Figure size.
    title : str
        Plot title.
    ylabel : str
        Y-axis label.
    use_bootstrap : bool
        If True and ci_lo/ci_hi columns exist, use bootstrap 95 % CIs
        instead of SEM error bars.
    save_path : str or None
        Base path (without extension) — saves .png, .svg, .pdf.

    Returns
    -------
    fig, ax
    """
    mpl.rcParams.update(_MODEL_RC)

    all_bins = sorted(df["bin_id"].unique())
    bins = [b for b in all_bins if b >= min_bin]
    n_all = len(all_bins)
    conc_vals = np.sort(df["conc"].unique())

    has_ci = ("ci_lo" in df.columns) and ("ci_hi" in df.columns)

    # Colormap — keep colour mapping relative to ALL bins for consistency
    try:
        cmap = mpl.colormaps.get_cmap(cmap_name)
    except AttributeError:
        cmap = mpl.cm.get_cmap(cmap_name)
    norm = mpl.colors.Normalize(vmin=0, vmax=max(n_all - 1, 1))

    fig, ax = plt.subplots(figsize=figsize)
    zero_pos = _log_conc_axis(ax, conc_vals)

    for b in bins:
        rank = all_bins.index(b)          # original rank for colour
        sub = df[df["bin_id"] == b].sort_values("conc")
        color = cmap(norm(rank))

        x = np.where(sub["conc"].values > 0, sub["conc"].values, zero_pos)
        expr_val = sub["expr_center"].iloc[0]
        label = f"PE-A {expr_val:.0f}"

        y = sub["response_mean"].values

        # Error bars: bootstrap CIs or SEM
        if use_bootstrap and has_ci:
            yerr_lo = y - sub["ci_lo"].values
            yerr_hi = sub["ci_hi"].values - y
            yerr = np.vstack([yerr_lo, yerr_hi])
        else:
            yerr = sub["response_sem"].values

        ax.errorbar(
            x, y, yerr=yerr,
            marker="o", markersize=4, linewidth=1.5,
            capsize=3, capthick=1,
            color=color, label=label,
        )

    ax.set_xlabel("Dopamine [M]", fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_title(title or "Dose-response by expression level", fontsize=12)
    ax.grid(True, which="major", alpha=0.3)

    # Legend — right side, outside axes, to avoid covering curves
    ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.02, 0.5),
              framealpha=0.9, borderaxespad=0)

    fig.tight_layout()

    if save_path:
        _save_multi(fig, save_path)

    return fig, ax

def plot_fit_overlay(
    df: pd.DataFrame,
    fit_result: dict,
    *,
    min_bin: int = 2,
    cmap_name: str = "viridis",
    n_curve_pts: int = 200,
    figsize: tuple = (6, 4.5),
    title: str = None,
    ylabel: str = "cAMP signal (Cit/KO ratio)",
    use_bootstrap: bool = True,
    show_params: bool = True,
    save_path: str = None,
):
    """
    Overlay smooth model-fit curves on the dose-response data.

    Parameters
    ----------
    df : pd.DataFrame
        Output of extract_dose_response().
    fit_result : dict
        Output of fit_single_receptor().
    min_bin : int
        Skip the *min_bin* lowest expression bins (default 2).
    n_curve_pts : int
        Number of log-spaced points for smooth model curves.
    use_bootstrap : bool
        Use bootstrap 95 % CIs if available, else SEM.
    show_params : bool
        Annotate fitted parameter values on the plot.
    save_path : str or None
        Base path (without extension).

    Returns
    -------
    fig, ax
    """
    mpl.rcParams.update(_MODEL_RC)
    p = fit_result["params"]
    Gpool = fit_result.get("Gpool", 1.0)
    KE = p.get("KE", 1.0)          # coupling efficiency (1.0 if not fitted)

    all_bins = sorted(df["bin_id"].unique())
    bins = [b for b in all_bins if b >= min_bin]
    n_all = len(all_bins)
    conc_vals = np.sort(df["conc"].unique())
    has_ci = ("ci_lo" in df.columns) and ("ci_hi" in df.columns)

    try:
        cmap = mpl.colormaps.get_cmap(cmap_name)
    except AttributeError:
        cmap = mpl.cm.get_cmap(cmap_name)
    norm = mpl.colors.Normalize(vmin=0, vmax=max(n_all - 1, 1))

    fig, ax = plt.subplots(figsize=figsize)
    zero_pos = _log_conc_axis(ax, conc_vals)

    # Smooth concentration grid for model curves
    real_concs = conc_vals[conc_vals > 0]
    conc_fine = np.logspace(
        np.log10(real_concs.min()) - 0.5,
        np.log10(real_concs.max()) + 0.3,
        n_curve_pts,
    )

    for b in bins:
        rank = all_bins.index(b)
        sub = df[df["bin_id"] == b].sort_values("conc")
        color = cmap(norm(rank))

        # Data points with error bars
        x_data = np.where(sub["conc"].values > 0, sub["conc"].values, zero_pos)
        y = sub["response_mean"].values

        if use_bootstrap and has_ci:
            yerr = np.vstack([y - sub["ci_lo"].values,
                              sub["ci_hi"].values - y])
        else:
            yerr = sub["response_sem"].values

        expr_val = sub["expr_center"].iloc[0]
        label = f"PE-A {expr_val:.0f}"
        ax.errorbar(
            x_data, y, yerr=yerr,
            marker="o", markersize=4, linewidth=0, elinewidth=1,
            capsize=3, capthick=1,
            color=color, zorder=5, label=label,
        )

        # Smooth model curve  (scale τ by KE if fitted)
        tau = sub["expr_median"].iloc[0] * KE
        rho0 = p.get("rho0", 0.0)
        m_val = p.get("m", 1.0)
        # Use fitted contamination if available, else histogram estimate
        _contam_fitted = fit_result.get("contam_fitted", {})
        if _contam_fitted and b in _contam_fitted:
            f_contam = _contam_fitted[b]
        elif "contam_frac" in sub.columns:
            f_contam = sub["contam_frac"].iloc[0]
        else:
            f_contam = 0.0
        contam_bg = fit_result.get("contam_response", 0.0)
        y_curve = operational_model(
            conc_fine, tau,
            Kd=p["Kd"], n=p["n"], Km=p["Km"],
            A=p["A"], y0=p["y0"], Gpool=Gpool, rho0=rho0, m=m_val,
        )
        y_curve = (1.0 - f_contam) * y_curve + f_contam * contam_bg

        # Model prediction at 0 nM — prepend to curve so line connects
        y_zero = operational_model(
            0.0, tau,
            Kd=p["Kd"], n=p["n"], Km=p["Km"],
            A=p["A"], y0=p["y0"], Gpool=Gpool, rho0=rho0, m=m_val,
        )
        y_zero = (1.0 - f_contam) * float(y_zero) + f_contam * contam_bg
        x_full = np.concatenate([[zero_pos], conc_fine])
        y_full = np.concatenate([[y_zero], y_curve])
        ax.plot(x_full, y_full, color=color, linewidth=1.5,
                alpha=0.85, zorder=3)

    ax.set_xlabel("Dopamine [M]", fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_title(title or "Operational model fit", fontsize=12)
    ax.grid(True, which="major", alpha=0.3)

    # Legend outside plot on the right
    ax.legend(fontsize=7, loc="center left", bbox_to_anchor=(1.02, 0.5),
              framealpha=0.9, borderaxespad=0)

    # Parameter annotation — below the plot, outside the axes
    if show_params:
        kd_val = p["Kd"]
        if kd_val > 1e-6:
            kd_str = f"Kd = {kd_val*1e6:.2f} µM"
        else:
            kd_str = f"Kd = {kd_val*1e9:.0f} nM"

        text_lines = [kd_str, f"n  = {p['n']:.2f}", f"Km = {p['Km']:.0f}"]
        if p.get("rho0", 0) > 0:
            text_lines.append(f"ρ₀ = {p['rho0']:.3f}")
        if p.get("m", 1.0) != 1.0:
            text_lines.append(f"m  = {p['m']:.2f}")
        if "KE" in p:
            text_lines.append(f"KE = {p['KE']:.3f}")
        text_lines.append(f"R² = {fit_result['r_squared']:.3f}")
        if fit_result.get("kd_fixed", False):
            text_lines[0] += "  (fixed)"

        params_text = "  |  ".join(text_lines)

        # tight_layout with bottom margin reserved for the params box
        fig.tight_layout(rect=[0, 0.09, 1, 1])
        fig.text(
            0.5, 0.035, params_text,
            fontsize=8,
            verticalalignment="center",
            horizontalalignment="center",
            bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                      alpha=0.9, edgecolor="0.7", linewidth=1),
        )
    else:
        fig.tight_layout()

    if save_path:
        _save_multi(fig, save_path)

    return fig, ax

def plot_fit_grid(
    df: pd.DataFrame,
    fit_result: dict,
    *,
    min_bin: int = 0,
    n_curve_pts: int = 200,
    use_bootstrap: bool = True,
    save_path: str = None,
):
    """
    Diagnostic plot: one subplot per expression bin showing data + fit.

    Useful for spotting per-bin systematic deviations that are hard to
    see in the combined overlay plot.

    Parameters
    ----------
    df : pd.DataFrame
        Output of extract_dose_response().
    fit_result : dict
        Output of fit_single_receptor().
    min_bin : int
        Skip the lowest *min_bin* expression bins.
    save_path : str or None
        Base path (without extension).

    Returns
    -------
    fig, axes
    """
    mpl.rcParams.update(_MODEL_RC)
    p = fit_result["params"]
    Gpool = fit_result.get("Gpool", 1.0)
    KE = p.get("KE", 1.0)
    rho0 = p.get("rho0", 0.0)
    m_val = p.get("m", 1.0)

    all_bins = sorted(df["bin_id"].unique())
    bins = [b for b in all_bins if b >= min_bin]
    n_bins = len(bins)
    has_ci = ("ci_lo" in df.columns) and ("ci_hi" in df.columns)

    # Grid layout — shared y-axis so efficacy differences are visible
    ncols = min(4, n_bins)
    nrows = int(np.ceil(n_bins / ncols))
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(3.5 * ncols, 3.0 * nrows),
                             sharey=True, squeeze=False)

    conc_vals = np.sort(df["conc"].unique())
    real_concs = conc_vals[conc_vals > 0]
    conc_fine = np.logspace(
        np.log10(real_concs.min()) - 0.5,
        np.log10(real_concs.max()) + 0.3,
        n_curve_pts,
    )

    try:
        cmap = mpl.colormaps.get_cmap("viridis")
    except AttributeError:
        cmap = mpl.cm.get_cmap("viridis")
    n_all = len(all_bins)
    norm = mpl.colors.Normalize(vmin=0, vmax=max(n_all - 1, 1))

    # Compute shared y-range from all data (tight, with small padding)
    all_y = df["response_mean"].values
    ci_max = df["ci_hi"].max() if "ci_hi" in df.columns else np.nanmax(all_y)
    y_lo = max(-0.1, np.nanmin(all_y) - 0.15)
    y_hi = max(ci_max, np.nanmax(all_y)) + 0.15

    for idx, b in enumerate(bins):
        row, col = divmod(idx, ncols)
        ax = axes[row][col]

        rank = all_bins.index(b)
        sub = df[df["bin_id"] == b].sort_values("conc")
        color = cmap(norm(rank))

        zero_pos = _log_conc_axis(ax, conc_vals)
        x_data = np.where(sub["conc"].values > 0, sub["conc"].values, zero_pos)
        y = sub["response_mean"].values

        if use_bootstrap and has_ci:
            yerr = np.vstack([y - sub["ci_lo"].values,
                              sub["ci_hi"].values - y])
        else:
            yerr = sub["response_sem"].values

        # Data
        ax.errorbar(x_data, y, yerr=yerr,
                     marker="o", markersize=5, linewidth=0, elinewidth=1.2,
                     capsize=3, capthick=1, color=color, zorder=5)

        # Model curve + 0 nM prediction connected (with contamination)
        tau = sub["expr_median"].iloc[0] * KE
        _contam_fitted = fit_result.get("contam_fitted", {})
        if _contam_fitted and b in _contam_fitted:
            f_contam = _contam_fitted[b]
        elif "contam_frac" in sub.columns:
            f_contam = sub["contam_frac"].iloc[0]
        else:
            f_contam = 0.0
        contam_bg = fit_result.get("contam_response", 0.0)
        y_curve = operational_model(
            conc_fine, tau,
            Kd=p["Kd"], n=p["n"], Km=p["Km"],
            A=p["A"], y0=p["y0"], Gpool=Gpool, rho0=rho0, m=m_val,
        )
        y_zero = operational_model(
            0.0, tau,
            Kd=p["Kd"], n=p["n"], Km=p["Km"],
            A=p["A"], y0=p["y0"], Gpool=Gpool, rho0=rho0, m=m_val,
        )
        y_curve = (1.0 - f_contam) * y_curve + f_contam * contam_bg
        y_zero = (1.0 - f_contam) * float(y_zero) + f_contam * contam_bg
        x_full = np.concatenate([[zero_pos], conc_fine])
        y_full = np.concatenate([[y_zero], y_curve])
        ax.plot(x_full, y_full, color=color, linewidth=2, alpha=0.85)

        expr_val = sub["expr_center"].iloc[0]
        ax.set_title(f"PE-A {expr_val:.0f}", fontsize=10, color=color,
                      fontweight="bold")
        ax.grid(True, alpha=0.3)
        ax.set_ylim(y_lo, y_hi)
        if row == nrows - 1 or idx + ncols >= n_bins:
            ax.set_xlabel("Dopamine [M]", fontsize=8)
        if col == 0:
            ax.set_ylabel("Cit/KO ratio", fontsize=9)
        ax.tick_params(labelsize=7)

    # Hide unused subplots
    for idx in range(n_bins, nrows * ncols):
        row, col = divmod(idx, ncols)
        axes[row][col].set_visible(False)

    fig.suptitle(
        f"Per-bin fit diagnostic  |  R² = {fit_result['r_squared']:.3f}",
        fontsize=12,
    )
    fig.tight_layout()

    if save_path:
        _save_multi(fig, save_path)

    return fig, axes

def plot_curve_collapse(
    df: pd.DataFrame,
    fit_result: dict,
    *,
    min_bin: int = 0,
    cmap_name: str = "viridis",
    n_curve_pts: int = 300,
    figsize: tuple = (6, 4.5),
    title: str = None,
    save_path: str = None,
    show_zero_conc: bool = False,
):
    """
    Curve collapse plot: rescale x-axis from [DA] to effective demand
    D = tau * rho([DA]), so all expression levels collapse onto a single
    master curve  S(D) = Gpool * D^m / (D^m + Km^m).

    If the model is correct, all data points should fall on one curve.
    This is the standard "data collapse" / "universal scaling" test.

    Parameters
    ----------
    df : pd.DataFrame
        Output of extract_dose_response_normalized().
    fit_result : dict
        Output of fit_single_receptor().
    min_bin : int
        Skip the lowest *min_bin* expression bins.
    save_path : str or None
        Base path (without extension).
    show_zero_conc : bool
        If True, plot 0 nM DA points at the left edge of the x-axis.
        Default False — they test only y0, not the curve shape, and
        when rho0 ≈ 0 they collapse to D ≈ 0 which distorts the axis.

    Returns
    -------
    fig, ax
    """
    mpl.rcParams.update(_MODEL_RC)
    p = fit_result["params"]
    Gpool = fit_result.get("Gpool", 1.0)
    KE = p.get("KE", 1.0)

    all_bins = sorted(df["bin_id"].unique())
    bins = [b for b in all_bins if b >= min_bin]
    n_all = len(all_bins)

    try:
        cmap = mpl.colormaps.get_cmap(cmap_name)
    except AttributeError:
        cmap = mpl.cm.get_cmap(cmap_name)
    norm_c = mpl.colors.Normalize(vmin=0, vmax=max(n_all - 1, 1))

    fig, ax = plt.subplots(figsize=figsize)

    rho0 = p.get("rho0", 0.0)
    m_val = p.get("m", 1.0)
    Kd = p["Kd"]
    n = p["n"]
    Km = p["Km"]
    A = p["A"]
    y0 = p["y0"]

    # Helper: compute rho(conc) — use exactly 0 for conc=0
    def _rho(conc_arr):
        conc_arr = np.asarray(conc_arr, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            conc_n = np.power(conc_arr, n)
            Kd_n = Kd ** n
            agonist_occ = np.where(conc_arr > 0, conc_n / (conc_n + Kd_n), 0.0)
        return rho0 + (1.0 - rho0) * agonist_occ

    # --- Pass 1: collect all non-zero D values to set axis range ---
    D_all_nonzero = []
    for b in bins:
        sub = df[df["bin_id"] == b]
        tau = sub["expr_median"].iloc[0] * KE
        conc_vals = sub["conc"].values
        rho_vals = _rho(conc_vals)
        D_vals = tau * rho_vals
        # Only include D values from non-zero concentrations
        mask_pos_conc = conc_vals > 0
        D_pos = D_vals[mask_pos_conc]
        D_all_nonzero.extend(D_pos[D_pos > 0].tolist())

    if not D_all_nonzero:
        D_lo, D_hi = 1e-3, 1e5
    else:
        D_lo = max(min(D_all_nonzero) / 5, 1e-6)
        D_hi = max(D_all_nonzero) * 5

    # Master curve on the data range
    D_fine = np.logspace(np.log10(D_lo), np.log10(D_hi), n_curve_pts)
    if m_val == 1.0:
        S_fine = Gpool * D_fine / (D_fine + Km)
    else:
        D_m = np.power(D_fine, m_val)
        Km_m = Km ** m_val
        S_fine = Gpool * D_m / (D_m + Km_m)
    y_master = y0 + A * S_fine

    ax.plot(D_fine, y_master, "k-", linewidth=2, alpha=0.7, label="Master curve",
            zorder=2)

    # --- Pass 2: plot data points ---
    # Position for 0-conc points if show_zero_conc=True
    D_zero_pos = D_lo * 0.3   # left of the axis

    for b in bins:
        rank = all_bins.index(b)
        sub = df[df["bin_id"] == b].sort_values("conc")
        color = cmap(norm_c(rank))
        tau = sub["expr_median"].iloc[0] * KE
        expr_val = sub["expr_center"].iloc[0]

        conc_vals = sub["conc"].values
        rho_vals = _rho(conc_vals)
        D_vals = tau * rho_vals

        y_obs = sub["response_mean"].values.copy()
        has_ci = ("ci_lo" in sub.columns) and ("ci_hi" in sub.columns)
        if has_ci:
            yerr = np.vstack([
                y_obs - sub["ci_lo"].values,
                sub["ci_hi"].values - y_obs,
            ])
        else:
            yerr = sub["response_sem"].values.copy()

        # Undo contamination correction so data falls on the master curve.
        # The fit predicts: y_obs = (1-f)*y_true + f*contam_bg
        # => y_true = (y_obs - f*contam_bg) / (1-f)
        # Skip bins with >50% contamination — the correction amplifies
        # noise too much (1/(1-0.9) = 10× error bar inflation).
        _contam_fitted = fit_result.get("contam_fitted", {})
        if _contam_fitted and b in _contam_fitted:
            f_c = _contam_fitted[b]
        elif "contam_frac" in sub.columns:
            f_c = float(sub["contam_frac"].iloc[0])
        else:
            f_c = 0.0
        if f_c > 0.50:
            continue  # too little real signal to show meaningfully
        contam_bg = fit_result.get("contam_response", 0.0)
        if f_c > 0.001:
            scale = 1.0 / (1.0 - f_c)
            y_obs = (y_obs - f_c * contam_bg) * scale
            if yerr.ndim == 2:
                yerr = yerr * scale
            else:
                yerr = yerr * scale

        # Separate zero-conc (D≈0) from positive-conc rows
        mask_pos = conc_vals > 0
        # Clamp very small D from numerical rho0 precision (treat < 1e-6 * D_lo as zero)
        D_effective_zero = D_vals < D_lo * 1e-3
        mask_show = mask_pos & ~D_effective_zero

        # Plot non-zero conc points
        if mask_show.any():
            label = f"PE-A {expr_val:.0f}"
            ax.errorbar(
                D_vals[mask_show], y_obs[mask_show],
                yerr=yerr[:, mask_show] if yerr.ndim == 2 else yerr[mask_show],
                marker="o", markersize=4, linewidth=0, elinewidth=1,
                capsize=2, capthick=0.8,
                color=color, zorder=5,
                label=label,
            )

        # Optionally plot 0-conc points at left margin
        if show_zero_conc:
            mask_zero = ~mask_show
            if mask_zero.any():
                ax.errorbar(
                    np.full(mask_zero.sum(), D_zero_pos),
                    y_obs[mask_zero],
                    yerr=yerr[:, mask_zero] if yerr.ndim == 2 else yerr[mask_zero],
                    marker="s", markersize=4, linewidth=0, elinewidth=1,
                    capsize=2, capthick=0.8,
                    color=color, alpha=0.5, zorder=4,
                )

    ax.set_xscale("log")
    ax.set_xlim(D_lo * 0.2, D_hi)
    ax.set_xlabel("Effective demand  D = τ × ρ([DA])", fontsize=11)
    ax.set_ylabel("Normalized cAMP (0=bg, 1=max)", fontsize=11)
    ax.set_title(title or "Curve collapse — universal scaling", fontsize=12)
    ax.grid(True, which="major", alpha=0.3)

    if show_zero_conc:
        ax.axvline(D_lo, color="0.7", linestyle=":", linewidth=1)
        ax.text(D_lo * 0.5, ax.get_ylim()[0] + 0.02, "0 nM",
                fontsize=7, ha="center", color="0.5", rotation=90, va="bottom")

    # Legend outside
    ax.legend(fontsize=7, loc="center left", bbox_to_anchor=(1.02, 0.5),
              framealpha=0.9, borderaxespad=0)

    fig.tight_layout()
    if save_path:
        _save_multi(fig, save_path)

    return fig, ax

def plot_pe_a_distribution(
    npy_dir: str,
    bin_edges: np.ndarray,
    bin_centers: np.ndarray = None,
    *,
    receptor: str = "DRD1",
    tag: str = "HALO",
    forskolin: "str | list" = "0",
    pe_a_threshold: float = 660.0,
    figsize: tuple = (8, 4),
    title: str = None,
    save_path: str = None,
):
    """
    Plot the PE-A (receptor expression) distribution with bin boundaries
    and centers marked, so the reader can see where the fitted bins fall
    on the overall expression distribution.

    Shows both the transfected receptor distribution and the None/None
    (untransfected) distribution for reference.

    Parameters
    ----------
    npy_dir : str
        Path to the .npy data directory.
    bin_edges : np.ndarray
        Array of bin edges used in the analysis.
    bin_centers : np.ndarray or None
        Array of bin centers (for annotation). If None, computed as
        geometric mean of adjacent edges.
    receptor : str
        Receptor name (default "DRD1").
    tag : str
        Tag used (default "HALO").
    pe_a_threshold : float
        PE-A threshold value to mark on the plot.
    save_path : str or None
        Base path (without extension).

    Returns
    -------
    fig, ax
    """
    import dopamine_pipeline as dp
    mpl.rcParams.update(_MODEL_RC)

    if bin_centers is None and bin_edges is not None:
        bin_centers = np.sqrt(bin_edges[:-1] * bin_edges[1:])

    # Normalise forskolin filter to a set (same logic as extract_dose_response_normalized)
    _fsk_set = {forskolin} if isinstance(forskolin, str) else set(forskolin)

    # Collect PE-A values from receptor files and None/None files
    pe_a_receptor = []
    pe_a_none = []

    all_files = dp._collect_files(npy_dir)
    for fp, meta in all_files:
        try:
            # _extract_channels returns (cit_g, ko_g, ratio, renamed_gated)
            _, _, _, renamed = dp._extract_channels(fp, gate_thresh=1.0)
        except Exception:
            continue
        pe_vals = renamed.get("PE-A")
        if pe_vals is None:
            continue

        r1 = meta.get("receptor_1", "None")
        r2 = meta.get("receptor_2", "None")
        is_ptx = meta.get("ptx", False) is True
        fsk_val = str(meta.get("forskolin", "0"))

        if r1 == receptor and r2 == "None" and fsk_val in _fsk_set and not is_ptx:
            pe_a_receptor.append(pe_vals)
        elif r1 == "None" and r2 == "None" and str(meta.get("forskolin", "0")) == "0" and not is_ptx:
            pe_a_none.append(pe_vals)

    fig, ax = plt.subplots(figsize=figsize)

    # Plot histograms of log10(PE-A) — this naturally spreads the data
    # evenly on a log axis and gives meaningful density values
    clip_lo = 10.0

    if pe_a_receptor:
        all_receptor = np.concatenate(pe_a_receptor)
        rec_pos = all_receptor[all_receptor > clip_lo]
        log_rec = np.log10(rec_pos)
        ax.hist(log_rec, bins=120, density=True, alpha=0.6, color="steelblue",
                label=f"{receptor} (n={len(all_receptor):,} cells)")

    if pe_a_none:
        all_none = np.concatenate(pe_a_none)
        none_pos = all_none[all_none > clip_lo]
        log_none = np.log10(none_pos)
        ax.hist(log_none, bins=120, density=True, alpha=0.5, color="gray",
                label=f"None/None (n={len(all_none):,} cells)")

    # X-axis in log10 units — add readable tick labels
    x_lo, x_hi = ax.get_xlim()
    tick_vals = [1, 2, 3, 4, 5]  # 10, 100, 1k, 10k, 100k
    tick_labels = ["10", "100", "1k", "10k", "100k"]
    ax.set_xticks(tick_vals)
    ax.set_xticklabels(tick_labels)

    # Mark bin edges as vertical lines (in log10 space)
    for i, edge in enumerate(bin_edges):
        if edge > clip_lo:
            ax.axvline(np.log10(edge), color="red", linewidth=0.7,
                       alpha=0.4, linestyle="--")

    # Mark bin centers with labeled ticks
    ymax = ax.get_ylim()[1]
    if bin_centers is not None:
        for i, center in enumerate(bin_centers):
            if center > clip_lo:
                lc = np.log10(center)
                ax.axvline(lc, color="darkred", linewidth=1.4, alpha=0.7,
                           linestyle="-")
                # Stagger label heights to avoid overlap
                y_frac = 0.92 - 0.06 * (i % 3)
                ax.annotate(
                    f"{center:.0f}", xy=(lc, ymax * y_frac),
                    fontsize=7, rotation=45, ha="left", va="bottom",
                    color="darkred", fontweight="bold",
                )

    # Mark PE-A threshold
    if pe_a_threshold > clip_lo:
        ax.axvline(np.log10(pe_a_threshold), color="orange", linewidth=2.5,
                   linestyle="-", alpha=0.8,
                   label=f"PE-A threshold ({pe_a_threshold:.0f})")

    ax.set_xlabel("PE-A (receptor surface expression)", fontsize=11)
    ax.set_ylabel("Density", fontsize=11)
    ax.set_title(title or f"{receptor} PE-A distribution with analysis bins",
                 fontsize=12)
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(True, which="major", alpha=0.2)

    fig.tight_layout()
    if save_path:
        _save_multi(fig, save_path)

    return fig, ax

def _save_multi(fig, base_path):
    """Save figure in png, svg, pdf formats."""
    base = base_path
    for ext in (".png", ".svg", ".pdf"):
        if base.endswith(ext):
            base = base[: -len(ext)]
    for ext in ("png", "svg", "pdf"):
        out = f"{base}.{ext}"
        fig.savefig(out, dpi=200, bbox_inches="tight")
        print(f"  Saved {out}")
