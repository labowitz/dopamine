"""Profile-likelihood sensitivity analysis for the Figure 2.6 joint fit.

Method (mirrors Fig 2.4 sensitivity SI): for each free parameter p of the
joint per-AC fit, hold p fixed at a grid of values around its point
estimate, refit all remaining parameters, and record the resulting chi-square.
Δχ² = chi² − chi²_min profile defines a likelihood-based 95% CI
(Δχ² < 3.841 cutoff for one fixed parameter at α = 0.05, 1 d.o.f.).

Two analyses:
  Block 1: Panel B per-AC DRD1 fit (15 free parameters)
           b0, b6, b7, b9, Vmax6/7/9, Km6/7/9, m6/7/9, gamma, K_sens
  Block 2: Panel D DRD2 ε fit (3 free parameters)
           D_FSK, eps6, eps7
           (ε_9 locked at 0; γ_FSK locked from Block 1)

Run:
  cd Fig2_6/sensitivity
  python profile_likelihood.py [--n_points N] [--span S] [--block 1|2|all]
                               [--smoke]
"""
from __future__ import annotations
import argparse, json, sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.stats import chi2

warnings.filterwarnings("ignore")

HERE = Path(__file__).resolve().parent
THESIS_ROOT = HERE.parent.parent
sys.path.insert(0, str(THESIS_ROOT / "_shared" / "src"))
sys.path.insert(0, str(THESIS_ROOT / "Figure_5" / "panel_b_DRD1_perAC_fit" / "src"))

# Reuse the canonical Panel B fit infrastructure
import fit_phase_d6 as F  # provides cost, theta_to_dict, PARAM_KEYS, ISOLATION_CONDS, get_bounds, load_panel_b, ...
import figure_style as fs

OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

CHI2_95 = chi2.ppf(0.95, df=1)  # 3.841

# Style
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "svg.fonttype": "path",
    "mathtext.fontset": "cm",
    "pdf.fonttype": 42,
})

# ── Block 1: Panel B fit (15 params) ─────────────────────────────────────────
def load_panel_b_anchor():
    """Load the cached canonical fit."""
    fp = THESIS_ROOT / "Figure_5" / "panel_b_DRD1_perAC_fit" / "data" / "phase_d6_results.json"
    return json.loads(fp.read_text())

def profile_panel_b(args):
    print("=" * 70)
    print("Block 1: Panel B per-AC DRD1 fit (15 parameters)")
    print("=" * 70)
    data = F.load_panel_b()
    bounds = F.get_bounds("widened")
    cached = load_panel_b_anchor()
    point = {k: float(cached["params"][k]) for k in F.PARAM_KEYS}
    cost_min_anchor = float(cached["cost"])
    print(f"Anchor cost (cached): {cost_min_anchor:.4f}")
    print(f"Free parameters: {F.PARAM_KEYS}")

    # Verify cost reproduces
    theta0 = np.array([point[k] for k in F.PARAM_KEYS])
    repro = F.cost(theta0, data, bounds)
    print(f"Reproduced anchor cost: {repro:.4f}")
    if abs(repro - cost_min_anchor) > 0.01:
        print(f"  WARN: cost reproduction off by {abs(repro - cost_min_anchor):.4f}")

    summary = []
    n_points = args.n_points
    span = args.span

    params_to_profile = F.PARAM_KEYS
    if args.smoke:
        params_to_profile = ["Vmax6", "Vmax7", "Vmax9"]
        n_points = 5

    for p_name in params_to_profile:
        pe = point[p_name]
        lo_b, hi_b = bounds[p_name]
        # Decide grid: log-spaced for K_m/Vmax, linear for m/b/gamma/K_sens
        if p_name.startswith("Km") or p_name.startswith("Vmax") or p_name == "K_sens":
            log_pe = np.log10(max(pe, 1e-12))
            grid = np.logspace(log_pe - span, log_pe + span, n_points)
        elif p_name.startswith("b"):
            # b's may include zero — use linear sweep
            delta = max(abs(pe), 0.05) * span * 2
            grid = np.linspace(max(0, pe - delta), pe + delta, n_points)
        else:
            delta = abs(pe) * span
            grid = np.linspace(max(lo_b, pe - delta), min(hi_b, pe + delta), n_points)
        # Clip into bounds
        grid = np.clip(grid, lo_b, hi_b)

        print(f"\n  profile {p_name} (point={pe:.4g}) ...", flush=True)
        rows = []
        free_keys = [k for k in F.PARAM_KEYS if k != p_name]
        free_init = [point[k] for k in free_keys]
        free_bounds = [bounds[k] for k in free_keys]

        for v in grid:
            v_clipped = float(np.clip(v, lo_b, hi_b))
            # Build cost function with p_name pinned at v
            def obj(theta_free, _vfix=v_clipped, _pn=p_name):
                full = list(theta_free)
                # Insert _vfix at p_name's index in PARAM_KEYS
                idx = F.PARAM_KEYS.index(_pn)
                full = full[:idx] + [_vfix] + full[idx:]
                return F.cost(np.array(full), data, bounds)

            # Optimize the free parameters
            try:
                res = minimize(obj, free_init, method="Nelder-Mead",
                               options=dict(xatol=1e-3, fatol=1e-4, maxiter=2000))
                cost_val = float(res.fun)
            except Exception as e:
                cost_val = np.nan
            rows.append({"param_value": v_clipped, "chi2": cost_val})

        df = pd.DataFrame(rows)
        df["dchi2"] = df["chi2"] - df["chi2"].min()
        df.to_csv(OUT / f"profile_panelB_{p_name}.csv", index=False)
        below = df[df["dchi2"] <= CHI2_95]
        if len(below) >= 2:
            ci_lo, ci_hi = below["param_value"].min(), below["param_value"].max()
        else:
            ci_lo = ci_hi = pe
        summary.append({
            "block": "Panel B",
            "param": p_name,
            "point_estimate": pe,
            "profile_ci_lo": ci_lo,
            "profile_ci_hi": ci_hi,
            "min_chi2": float(df["chi2"].min()),
            "anchor_chi2": float(repro),
            "identifiable": ci_hi > ci_lo,
            "at_bound_lo": pe <= lo_b * 1.001 + 1e-6,
            "at_bound_hi": pe >= hi_b * 0.999,
        })
        print(f"    CI [{ci_lo:.4g}, {ci_hi:.4g}]  identifiable={summary[-1]['identifiable']}", flush=True)

    return summary

# ── Block 2: Panel D DRD2 ε fit (3 params) ───────────────────────────────────
# We import the exact panel D fit script if possible; otherwise re-implement
# the simplified ε-fit here.

def profile_panel_d(args, panel_b_summary=None):
    print("\n" + "=" * 70)
    print("Block 2: Panel D DRD2 ε fit (3 parameters)")
    print("=" * 70)

    # Load Panel D anchor fit
    fp = THESIS_ROOT / "Figure_5" / "panel_d_DRD2_doseresponse" / "data" / "panel_d_gi_results_2eps.json"
    cached = json.loads(fp.read_text())
    point = dict(cached["free_params"])
    print(f"Anchor params: {point}")
    print(f"Anchor R²: {cached['fit_metrics']['global_r2']:.4f}")

    # Panel D (DRD2) per-AC profile likelihood is produced by the companion
    # script profile_likelihood_panelD.py in this folder; this function only
    # loads the Panel D anchor fit above for reporting and returns no profile.
    return []

# ── Plotting ─────────────────────────────────────────────────────────────────
def plot_profile(df, point_estimate, param_name, ax, log_x=False):
    valid = df.dropna(subset=["dchi2"])
    if valid.empty:
        ax.text(0.5, 0.5, "no fit", transform=ax.transAxes, ha="center")
        return
    YCAP = CHI2_95 * 3.0
    plot_y = np.minimum(valid["dchi2"].values, YCAP)
    ax.plot(valid["param_value"].values, plot_y, "ko-", lw=1.0, ms=2.5)
    ax.axhline(CHI2_95, color="red", lw=0.8, ls="--")
    ax.axvline(point_estimate, color="blue", lw=0.8, ls=":")
    ax.set_ylim(-0.3, YCAP * 1.05)
    ax.set_title(param_name, fontsize=7, pad=2)
    if log_x:
        ax.set_xscale("log")
    ax.tick_params(labelsize=6)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_points", type=int, default=15)
    ap.add_argument("--span", type=float, default=0.7)
    ap.add_argument("--block", choices=["1", "2", "all"], default="all")
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()

    summary = []
    if args.block in ("1", "all"):
        summary += profile_panel_b(args)
    if args.block in ("2", "all"):
        summary += profile_panel_d(args)

    if not summary:
        print("No summary rows generated.")
        return

    summ_df = pd.DataFrame(summary)
    summ_df.to_csv(OUT / "profile_summary_table.csv", index=False)
    print("\n=== Summary ===")
    print(summ_df.to_string(index=False))

    # Build figure: 3 columns × ceil(n_params/3) rows
    if args.smoke:
        return  # don't render in smoke mode

    panel_b_params = [p for p in F.PARAM_KEYS if p in summ_df["param"].values]
    n_params = len(panel_b_params)
    if n_params == 0:
        return
    n_cols = 3
    n_rows = (n_params + n_cols - 1) // n_cols
    fig, axes = plt.subplots(n_rows, n_cols,
                             figsize=(fs.cm_to_inch(17.4),
                                      fs.cm_to_inch(2.6 * n_rows)),
                             squeeze=False)
    log_params = {"Km6", "Km7", "Km9", "Vmax6", "Vmax7", "Vmax9", "K_sens"}
    for i, p_name in enumerate(panel_b_params):
        r, c = divmod(i, n_cols)
        fp = OUT / f"profile_panelB_{p_name}.csv"
        if not fp.exists():
            axes[r][c].set_visible(False); continue
        df = pd.read_csv(fp)
        row = summ_df[summ_df["param"] == p_name]
        plot_profile(df, row["point_estimate"].iloc[0], p_name,
                     axes[r][c], log_x=p_name in log_params)
        axes[r][c].set_xlabel(p_name, fontsize=7)
    # Hide empty
    for j in range(n_params, n_rows * n_cols):
        r, c = divmod(j, n_cols)
        axes[r][c].set_visible(False)
    # y-label only on left column
    for r in range(n_rows):
        axes[r][0].set_ylabel(r"$\Delta\chi^2$", fontsize=7)
    fig.tight_layout()
    for ext in ("svg", "png", "pdf"):
        out = OUT / f"profile_grid_panelB.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Saved {out}")

if __name__ == "__main__":
    main()
