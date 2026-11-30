"""Profile-likelihood sensitivity for Panel D (DRD2 2-ε fit, 3 free params).

Mirrors the Panel B profile script. For each of D_FSK, ε_6, ε_7, sweep over
a grid, refit the remaining two parameters, and record chi-square. The
Δχ² < 3.841 cutoff defines a 95% CI for each parameter (1 d.o.f., α = 0.05).

ε_9 is locked at 0 (identifiability, Methods §2.7.5); γ_FSK is locked at
γ_Gs from Panel B (cross-fit hand-off).

Outputs:
    outputs/profile_panelD_<param>.csv      per-parameter sweep
    outputs/profile_summary_panelD.csv      CIs
    outputs/profile_grid_panelD.{svg,png,pdf} 1×3 figure
"""
from __future__ import annotations
import json, sys, warnings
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
sys.path.insert(0, str(THESIS_ROOT / "Figure_5" / "panel_d_DRD2_doseresponse" / "src"))

import fit_panel_d_gi_2eps as PD       # provides cost, fit, GAMMA_GS, FIT_CONDS
from fit_panel_d_gi import load_panel_d_data
import figure_style as fs

OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
CHI2_95 = chi2.ppf(0.95, df=1)        # 3.841

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "svg.fonttype": "path",
    "mathtext.fontset": "cm",
    "pdf.fonttype": 42,
})

PARAM_KEYS = ["D_FSK", "eps6", "eps7"]
# Grid bounds (matching the cost-function gates inside fit_panel_d_gi_2eps.cost)
BOUNDS = {"D_FSK": (1e-3, 200.0), "eps6": (0.0, 1.05), "eps7": (-1.0, 1.05)}

def cost_full(theta_full, data):
    """Wrap PD.cost with the locked γ_FSK = GAMMA_GS."""
    return PD.cost(theta_full, data, PD.GAMMA_GS)

def profile_one(p_name, point, data, n_points=21, span=0.8):
    pe = float(point[p_name])
    lo_b, hi_b = BOUNDS[p_name]
    if p_name == "D_FSK":
        log_pe = np.log10(max(pe, 1e-3))
        grid = np.logspace(log_pe - span, log_pe + span, n_points)
    else:
        # ε's: linear sweep over a wide window (span scales the half-width)
        delta = max(abs(pe), 0.5) * span * 2
        grid = np.linspace(pe - delta, pe + delta, n_points)
    grid = np.clip(grid, lo_b, hi_b)

    free_idx = [i for i, k in enumerate(PARAM_KEYS) if k != p_name]
    free_init = [point[PARAM_KEYS[i]] for i in free_idx]

    rows = []
    for v in grid:
        v_clip = float(np.clip(v, lo_b, hi_b))
        def obj(theta_free, _v=v_clip, _pn=p_name):
            full = list(theta_free)
            idx = PARAM_KEYS.index(_pn)
            full = full[:idx] + [_v] + full[idx:]
            return cost_full(np.array(full), data)
        try:
            res = minimize(obj, free_init, method="Nelder-Mead",
                           options=dict(xatol=1e-4, fatol=1e-6, maxiter=2000))
            cost_val = float(res.fun)
        except Exception:
            cost_val = np.nan
        rows.append({"param_value": v_clip, "chi2": cost_val})
    df = pd.DataFrame(rows)
    df["dchi2"] = df["chi2"] - df["chi2"].min()
    df.to_csv(OUT / f"profile_panelD_{p_name}.csv", index=False)
    below = df[df["dchi2"] <= CHI2_95]
    if len(below) >= 2:
        ci_lo = float(below["param_value"].min())
        ci_hi = float(below["param_value"].max())
    else:
        ci_lo = ci_hi = pe
    return df, {"param": p_name, "point_estimate": pe,
                "profile_ci_lo": ci_lo, "profile_ci_hi": ci_hi,
                "min_chi2": float(df["chi2"].min()),
                "identifiable": ci_hi > ci_lo,
                "at_bound_lo": pe <= lo_b * 1.001 + 1e-6,
                "at_bound_hi": pe >= hi_b * 0.999}

def plot_profile(df, point_estimate, param_name, ax, log_x=False):
    YCAP = CHI2_95 * 3.0
    valid = df.dropna(subset=["dchi2"])
    if valid.empty:
        ax.text(0.5, 0.5, "no fit", transform=ax.transAxes, ha="center")
        return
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
    print("=" * 70)
    print("Profile-likelihood: Panel D 2-ε fit (3 params, ε_9 = 0 locked)")
    print("=" * 70)
    fp = THESIS_ROOT / "Figure_5" / "panel_d_DRD2_doseresponse" / "data" / "panel_d_gi_results_2eps.json"
    cached = json.loads(fp.read_text())
    point = {k: float(v) for k, v in cached["free_params"].items()}
    print(f"Anchor: {point}")
    data = load_panel_d_data()

    # Verify we reproduce cached cost
    theta0 = np.array([point[k] for k in PARAM_KEYS])
    repro = cost_full(theta0, data)
    cached_sse = float(cached["fit_metrics"]["sse"])
    print(f"Reproduced cost: {repro:.4f}  (cached SSE: {cached_sse:.4f})")

    summary, dfs = [], {}
    for p_name in PARAM_KEYS:
        print(f"\n  profile {p_name} (point={point[p_name]:.4g}) ...", flush=True)
        df, srow = profile_one(p_name, point, data)
        summary.append(srow)
        dfs[p_name] = df
        print(f"    CI [{srow['profile_ci_lo']:.4g}, {srow['profile_ci_hi']:.4g}]  "
              f"identifiable={srow['identifiable']}", flush=True)

    summ_df = pd.DataFrame(summary)
    summ_df.to_csv(OUT / "profile_summary_panelD.csv", index=False)
    print("\n=== Panel D summary ===")
    print(summ_df.to_string(index=False))

    fig, axes = plt.subplots(1, 3, figsize=(fs.cm_to_inch(17.4), fs.cm_to_inch(5.0)))
    for ax, p_name in zip(axes, PARAM_KEYS):
        plot_profile(dfs[p_name], point[p_name], p_name, ax,
                     log_x=(p_name == "D_FSK"))
    fig.suptitle(r"Profile-likelihood ($\Delta\chi^2$) — Panel D 2-$\epsilon$ fit",
                 fontsize=8, y=1.02)
    fig.tight_layout()
    for ext in ["svg", "png", "pdf"]:
        fp_out = OUT / f"profile_grid_panelD.{ext}"
        fig.savefig(fp_out, dpi=300, bbox_inches="tight")
        print(f"  → {fp_out}")
    plt.close(fig)

if __name__ == "__main__":
    main()
