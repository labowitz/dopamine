"""Profile-likelihood sensitivity analysis for the per-receptor operational
model fits of Figure 2.4A.

Method: for each receptor R and each fitted parameter p, hold p fixed at a
grid of values around its point estimate, refit all other parameters with
the canonical `dm.fit_single_receptor`, and record the resulting weighted
chi-square. The Δχ² = chi² − chi²_min profile defines a likelihood-based
95% confidence interval (Δχ² < 3.841 cutoff for one fixed parameter at
α = 0.05, d.o.f. = 1).

Why profile-likelihood: it's the standard, most-interpretable readout for
nonlinear-regression parameter identifiability. Sharp profile means the
parameter is well-constrained. Flat profile means the data cannot
determine that parameter. The 95% CI from the Δχ² = 3.84 cutoff doesn't
assume parameter symmetry; it traces the actual likelihood surface.

Implementation notes
--------------------
- Re-uses `extract_from_datagated()` from `_extract_helper.py` (a clean lift
  of cell 9 of Fig2_4a_all_receptors.ipynb) so the data pipeline is
  identical to the canonical panel-A fit.
- A parameter is held fixed by passing tight bounds around the grid value
  via `param_spec=(v, v - eps, v + eps)`, which the canonical
  `fit_single_receptor` already supports.
- DRD1 truncation (drop bins where vehicle response > 55% FSK_CEILING) is
  applied here just as in the panel-A notebook.

Run
---
  cd Fig2_4/sensitivity
  python profile_likelihood.py [--receptor DRD1] [--n_points 25] [--span 1.0]

Outputs
-------
  outputs/profile_<receptor>_<param>.csv      — (param_value, chi2, dchi2)
  outputs/profile_summary_table.csv           — point + 95% CI per param
  outputs/profile_grid.{svg,png}              — SI figure
"""

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.stats import chi2

warnings.filterwarnings("ignore")

# ── Project paths ────────────────────────────────────────────────────────────
HERE = Path(__file__).resolve().parent
THESIS_ROOT = HERE.parent.parent
sys.path.insert(0, str(THESIS_ROOT / "_shared"))
sys.path.insert(0, str(THESIS_ROOT / "_shared" / "src"))
sys.path.insert(0, str(HERE))

import dopamine_model as dm  # noqa: E402
import figure_style as fs    # noqa: E402
from _extract_helper import (  # noqa: E402
    extract_from_datagated, measure_reporter_floor,
    CONDITION_DIRS, DATES, FSK_CEILING,
)

OUT_DIR = HERE / "outputs"
OUT_DIR.mkdir(exist_ok=True)
DATA_GATED = THESIS_ROOT / "DataGated_npy"

# ── Style ────────────────────────────────────────────────────────────────────
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "svg.fonttype": "path",
    "mathtext.fontset": "cm",
    "pdf.fonttype": 42,
})

CHI2_95 = chi2.ppf(0.95, df=1)   # ≈ 3.841

# ── Per-receptor fit configuration (mirrors panel-A notebook cell ~630) ─────
RECEPTOR_CFG = {
    "DRD1": dict(
        n_bins=14, pe_a_thresh=120.0,
        truncate=True, vehicle_ceiling_frac=0.55,
        fit_kwargs=dict(
            fix_Kd=True, fit_m=True, fit_contam=True,
            min_bin=0, contam_response=None,  # filled at runtime (Gs)
            n_bootstrap=0, verbose=False,
        ),
        param_spec={
            "Kd":   (2.356e-6, 1e-10, 1e-3),
            "n":    (1.0, 0.3, 4.0),
            "Km":   (500.0, 1.0, 1e7),
            "A":    (1.0, 0.01, 5.0),
            "y0":   (0.0, -0.5, 0.5),
            "rho0": (0.01, 0.0, 0.5),
            "m":    (1.5, 1.0, 5.0),
        },
        coupling="Gs",
    ),
    "DRD5": dict(
        n_bins=5, pe_a_thresh=120.0,
        truncate=False, vehicle_ceiling_frac=0.55,
        fit_kwargs=dict(
            fix_Kd=True, fit_m=True, fit_contam=True,
            min_bin=0, contam_response=None,
            n_bootstrap=0, verbose=False,
        ),
        param_spec={
            "Kd":   (229e-9, 1e-10, 1e-3),
            "n":    (1.0, 0.3, 4.0),
            "Km":   (500.0, 1.0, 1e7),
            "A":    (1.0, 0.01, 5.0),
            "y0":   (0.0, -0.5, 0.5),
            "rho0": (0.01, 0.0, 0.5),
            "m":    (1.5, 1.0, 5.0),
        },
        coupling="Gs",
    ),
    "DRD2": dict(
        n_bins=5, pe_a_thresh=120.0,
        truncate=False, vehicle_ceiling_frac=0.55,
        fit_kwargs=dict(
            fix_Kd=True, fit_m=True, fit_contam=True,
            min_bin=0, contam_response=1.0,  # forskolin Gi
            n_bootstrap=0, verbose=False,
        ),
        param_spec={
            "Kd":   (257e-9, 1e-10, 1e-3),
            "n":    (1.0, 0.3, 4.0),
            "Km":   (500.0, 1.0, 1e7),
            "A":    (-1.0, -5.0, -0.01),  # Gi: amplitude is negative
            "y0":   (1.0, 0.5, 1.5),
            "rho0": (0.01, 0.0, 0.5),
            "m":    (1.5, 1.0, 5.0),
        },
        coupling="Gi",
    ),
    "DRD4": dict(
        n_bins=5, pe_a_thresh=120.0,
        truncate=False, vehicle_ceiling_frac=0.55,
        fit_kwargs=dict(
            fix_Kd=True, fit_m=True, fit_contam=True,
            min_bin=0, contam_response=1.0,
            n_bootstrap=0, verbose=False,
        ),
        param_spec={
            "Kd":   (8e-9, 1e-10, 1e-3),
            "n":    (1.0, 0.3, 4.0),
            "Km":   (500.0, 1.0, 1e7),
            "A":    (-1.0, -5.0, -0.01),
            "y0":   (1.0, 0.5, 1.5),
            "rho0": (0.01, 0.0, 0.5),
            "m":    (1.5, 1.0, 5.0),
        },
        coupling="Gi",
    ),
}

# Parameters to profile
PROFILE_PARAMS = ["n", "Km", "m", "A", "y0", "rho0"]

# ── Load panel-A point estimates ────────────────────────────────────────────
def load_panel_a_fits():
    # Ships in the deposit under Tables/. The old path pointed at
    # Fig2_4/panel_a_doseresponse/ in the authors' working tree, which does not
    # exist here; that copy is byte-identical to the Tables/ one.
    fits_path = next(
        (c for c in (
            THESIS_ROOT / "Tables" / "Table_S1_per_receptor_fits" /
            "Fig2_4a_all_receptors_params.json",
            THESIS_ROOT / "Fig2_4" / "panel_a_doseresponse" /
            "Fig2_4a_all_receptors_params.json") if c.exists()), None)
    if fits_path is None:
        raise SystemExit(
            "Fig2_4a_all_receptors_params.json not found under "
            f"{THESIS_ROOT}/Tables/Table_S1_per_receptor_fits/. It holds the "
            "per-receptor point estimates this scan profiles around.")
    with open(fits_path) as f:
        return json.load(f)

def panel_a_point(panel_a_rec, key):
    p = panel_a_rec["params"][key]
    return p["value"] if isinstance(p, dict) else p

# ── DRD1-style truncation (bins where vehicle > 55% of ceiling) ─────────────
def apply_truncation(df, frac_cutoff, fsk_ceiling, reporter_bg):
    veh = df[df["conc"] == 0].sort_values("bin_id")
    keep = []
    denom = fsk_ceiling - reporter_bg
    for _, row in veh.iterrows():
        raw_ratio = row["response_mean"] * denom + reporter_bg
        if raw_ratio / fsk_ceiling < frac_cutoff:
            keep.append(int(row["bin_id"]))
    return df[df["bin_id"].isin(keep)].copy()

# ── PBS contam response (matches panel-A notebook) ──────────────────────────
def measure_pbs_contam_response(data_root, fsk_ceiling, reporter_bg_old):
    import os, glob
    import qc_diagnostics as qc
    ctrl_path = os.path.join(data_root, "control__PBS")
    ctrl_ratios = []
    for fp in sorted(glob.glob(os.path.join(ctrl_path, "*.npy"))):
        d = qc.load_and_gate(fp)
        ctrl_ratios.append(np.median(d["ratio"]))
    if not ctrl_ratios:
        return 0.0
    denom = fsk_ceiling - reporter_bg_old
    return float(np.mean([(r - reporter_bg_old) / denom for r in ctrl_ratios]))

# ── Profile-likelihood loop ─────────────────────────────────────────────────
def build_warm_param_spec(cfg, panel_a_rec):
    """Replace each param_spec's *initial value* with the canonical panel-A
    point estimate so the optimizer warm-starts in the canonical basin."""
    spec = {k: list(t) for k, t in cfg["param_spec"].items()}
    for k in ("n", "Km", "m", "A", "y0", "rho0"):
        if k in panel_a_rec["params"] and isinstance(panel_a_rec["params"][k], dict):
            init = float(panel_a_rec["params"][k]["value"])
            lo, hi = spec[k][1], spec[k][2]
            # Make sure init is within bounds; widen if necessary
            spec[k][0] = init
            if init < lo:
                spec[k][1] = init * 0.5 if init > 0 else init * 1.5
            if init > hi:
                spec[k][2] = init * 1.5 if init > 0 else init * 0.5
    return {k: tuple(v) for k, v in spec.items()}

def profile_one_param(df, cfg, warm_spec, param_name, point_estimate,
                      receptor, n_points=25, span=1.0):
    """Sweep `param_name` around `point_estimate` and refit at each grid point.
    Returns DataFrame[param_value, chi2, dchi2]."""
    pe = point_estimate
    if param_name == "Km":
        log_pe = np.log10(max(pe, 1e-12))
        grid = np.logspace(log_pe - span, log_pe + span, n_points)
    elif param_name in ("n", "m"):
        lo, hi = max(0.05, pe * (1 - span)), pe * (1 + span)
        grid = np.linspace(lo, hi, n_points)
    elif param_name in ("A", "y0"):
        delta = abs(pe) * span
        grid = np.linspace(pe - delta, pe + delta, n_points)
    else:  # rho0
        grid = np.linspace(0.0, max(pe * (1 + span), pe + 0.05), n_points)

    eps = max(1e-9 * abs(pe), 1e-12)
    rows = []
    for v in grid:
        # Warm-start from canonical, pin profiled param via tight bounds
        spec = {k: tuple(t) for k, t in warm_spec.items()}
        # Make sure the pinned value is within the original bounds
        lo_orig, hi_orig = spec[param_name][1], spec[param_name][2]
        v_clipped = float(np.clip(v, lo_orig, hi_orig))
        spec[param_name] = (v_clipped, v_clipped - eps, v_clipped + eps)
        try:
            res = dm.fit_single_receptor(
                df, receptor=receptor, param_spec=spec, **cfg["fit_kwargs"],
            )
            chi2_val = float(res["chi2"])
        except Exception:
            chi2_val = np.nan
        rows.append({"param_value": float(v), "chi2": chi2_val})

    out = pd.DataFrame(rows)
    out["dchi2"] = out["chi2"] - out["chi2"].min()
    return out

# ── Plotting ─────────────────────────────────────────────────────────────────
def plot_profile(df, point_estimate, param_name, receptor, ax):
    valid = df.dropna(subset=["dchi2"])
    if valid.empty:
        ax.text(0.5, 0.5, "no fit", transform=ax.transAxes, ha="center")
        return
    # Clip Δχ² to a fixed cap so near-minimum shape is visible
    YCAP = CHI2_95 * 3.0   # ≈ 11.5
    plot_y = np.minimum(valid["dchi2"].values, YCAP)
    ax.plot(valid["param_value"].values, plot_y, "ko-", lw=1.0, ms=2.5)
    ax.axhline(CHI2_95, color="red", lw=0.8, ls="--")
    ax.axvline(point_estimate, color="blue", lw=0.8, ls=":")
    ax.set_ylim(-0.3, YCAP * 1.05)
    ax.set_title(f"{receptor}: {param_name}", fontsize=7, pad=2)
    if param_name == "Km":
        ax.set_xscale("log")
    ax.tick_params(labelsize=6)
    ax.set_xlabel(param_name, fontsize=7)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", default=None,
                    help="Run a single receptor; default: all four")
    ap.add_argument("--n_points", type=int, default=25)
    ap.add_argument("--span", type=float, default=1.0)
    ap.add_argument("--smoke", action="store_true",
                    help="Smoke test: 1 receptor (DRD1), 1 param (Km), 3 points")
    args = ap.parse_args()

    # Smoke-test override
    if args.smoke:
        args.receptor = "DRD1"
        args.n_points = 3

    # Reporter floor + PBS contam
    print("Measuring reporter floor and contamination...")
    rbg_old, rbg_new, _, _ = measure_reporter_floor(str(DATA_GATED))
    print(f"  reporter_bg_old = {rbg_old:.4f}, reporter_bg_new = {rbg_new:.4f}")
    contam_gs = measure_pbs_contam_response(str(DATA_GATED), FSK_CEILING, rbg_old)
    print(f"  contam_response (Gs)  = {contam_gs:.4f}")

    # Patch contam_response in Gs configs
    for r in ("DRD1", "DRD5"):
        RECEPTOR_CFG[r]["fit_kwargs"]["contam_response"] = contam_gs

    panel_a = load_panel_a_fits()
    # Default is the published two-row grid. DRD3/4/5 were removed from the
    # manuscript during revision; pass --receptor to profile one of them.
    receptors = [args.receptor] if args.receptor else ["DRD1", "DRD2"]
    profile_params = ["Km"] if args.smoke else PROFILE_PARAMS

    summary = []
    for rec in receptors:
        if rec not in RECEPTOR_CFG:
            print(f"[skip] {rec}: no config")
            continue
        cfg = RECEPTOR_CFG[rec]

        print(f"\n=== {rec} === extracting per-bin data ...")
        df, info = extract_from_datagated(
            str(DATA_GATED), CONDITION_DIRS[rec], DATES[rec],
            n_bins=cfg["n_bins"], pe_a_thresh=cfg["pe_a_thresh"],
            reporter_bg_old=rbg_old, reporter_bg_new=rbg_new,
            verbose=False,
        )
        if df.empty:
            print(f"  no data — skipping")
            continue

        # Apply DRD1-style truncation if requested
        if cfg["truncate"]:
            n_before = df["bin_id"].nunique()
            df = apply_truncation(df, cfg["vehicle_ceiling_frac"],
                                  FSK_CEILING, rbg_old)
            print(f"  truncated: {n_before} → {df['bin_id'].nunique()} bins kept")
        print(f"  {len(df)} (bin × dose) rows, "
              f"{df['bin_id'].nunique()} bins, "
              f"{df['conc'].nunique()} doses")

        if rec not in panel_a:
            print(f"  no panel-A JSON for {rec} — skipping")
            continue
        rec_fit = panel_a[rec]

        # Build warm-start spec from canonical panel-A point estimates
        warm_spec = build_warm_param_spec(cfg, rec_fit)

        # Sanity: warm-started baseline fit χ²
        try:
            baseline = dm.fit_single_receptor(
                df, receptor=rec, param_spec=warm_spec, **cfg["fit_kwargs"],
            )
            print(f"  baseline χ² = {baseline['chi2']:.3f}, "
                  f"R² = {baseline['r_squared']:.4f}, "
                  f"Kd = {baseline['params']['Kd']:.3g}")
        except Exception as e:
            print(f"  BASELINE FIT FAILED: {e}")
            continue

        for p in profile_params:
            if p not in rec_fit["params"] or not isinstance(
                rec_fit["params"][p], dict
            ):
                continue
            point = panel_a_point(rec_fit, p)
            print(f"  profile {p} (point={point:.4g}) ...", end=" ", flush=True)
            prof = profile_one_param(
                df, cfg, warm_spec, p, point, receptor=rec,
                n_points=args.n_points, span=args.span,
            )
            prof.to_csv(OUT_DIR / f"profile_{rec}_{p}.csv", index=False)

            below = prof[prof["dchi2"] <= CHI2_95]
            if len(below) >= 2:
                ci_lo, ci_hi = (below["param_value"].min(),
                                below["param_value"].max())
            else:
                ci_lo = ci_hi = point

            summary.append({
                "receptor": rec, "param": p,
                "point_estimate": point,
                "profile_ci_lo": ci_lo,
                "profile_ci_hi": ci_hi,
                "identifiable": ci_hi > ci_lo,
            })
            print(f"CI [{ci_lo:.4g}, {ci_hi:.4g}]")

    summ_df = pd.DataFrame(summary)
    if not summ_df.empty:
        summ_df.to_csv(OUT_DIR / "profile_summary_table.csv", index=False)
        print("\n=== Summary ===")
        print(summ_df.to_string(index=False))

    # Build grid figure if we have data
    if summary and not args.smoke:
        n_rec = len(receptors)
        n_par = len(profile_params)
        fig, axes = plt.subplots(
            n_rec, n_par,
            figsize=(fs.cm_to_inch(17.4), fs.cm_to_inch(2.8 * n_rec)),
            squeeze=False,
        )
        for i, rec in enumerate(receptors):
            for j, p in enumerate(profile_params):
                fp = OUT_DIR / f"profile_{rec}_{p}.csv"
                if not fp.exists():
                    axes[i][j].set_visible(False)
                    continue
                prof = pd.read_csv(fp)
                row = summ_df[(summ_df.receptor == rec) & (summ_df.param == p)]
                if not row.empty:
                    plot_profile(prof, row["point_estimate"].iloc[0],
                                 p, rec, axes[i][j])
        for ax in axes[:, 0]:
            ax.set_ylabel(r"$\Delta\chi^2$", fontsize=7)
        fig.tight_layout()
        for ext in ("svg", "png"):
            out = OUT_DIR / f"profile_grid.{ext}"
            fig.savefig(out, dpi=300, bbox_inches="tight")
            print(f"Saved: {out}")

if __name__ == "__main__":
    main()
