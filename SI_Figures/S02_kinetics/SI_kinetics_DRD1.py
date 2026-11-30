"""SI Figure — DRD1 kinetics: 3-panel (traces + expression-gates histogram +
initial-rate vs gate) for the multiplexed assay.

Publication style: 17.4 cm canvas width × ~5.5 cm height; Arial 7pt; uses the
shared figure_style palette so it composites cleanly with other thesis figures.

Inputs (gated single-cell .npy files in DataGated_npy):
  ../../../DataGated_npy/HALO-DRD1__dopamine__kinetics-100uM/
    A1_HALO-DRD1_None_dopamine_1e-4_kinetics_20251124.npy
    A2_HALO-DRD1_None_dopamine_1e-4_kinetics_20251124.npy
    A3_HALO-DRD1_None_dopamine_1e-4_kinetics_20251124.npy

Run:
  cd Fig2_3/SI/SI_kinetics_DRD1
  python SI_kinetics_DRD1.py

Outputs SI_kinetics_DRD1.{svg,pdf,png} alongside this script.
"""

import sys, glob, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

# ── Paths ────────────────────────────────────────────────────────────────────
HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
DEPOSIT_ROOT = next((p for p in (HERE, *HERE.parents)
                     if (p / ".project_root").exists()), HERE.parent.parent)
sys.path.insert(0, str(DEPOSIT_ROOT / "_shared" / "src"))
from figure_style import (
    apply_style, save_panel, cm_to_inch,
)
apply_style()

# Hard-pin Arial 7pt and disable constrained_layout (we drive layout ourselves)
mpl.rcParams['figure.constrained_layout.use'] = False
FS = 7
for k in ('font.size', 'axes.labelsize', 'axes.titlesize',
          'xtick.labelsize', 'ytick.labelsize', 'legend.fontsize'):
    mpl.rcParams[k] = FS
mpl.rcParams['font.family'] = 'sans-serif'
mpl.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
mpl.rcParams['font.weight'] = 'normal'
mpl.rcParams['axes.titleweight'] = 'normal'

# The gated single-cell arrays are too large to ship with the code and are
# distributed separately. Looked for inside the deposit first, then beside it.
CONDITION = "HALO-DRD1__dopamine__kinetics-100uM"
KINETIC_DIR = next(
    (c for c in (DEPOSIT_ROOT / "DataGated_npy" / CONDITION,
                 DEPOSIT_ROOT / "data" / "DataGated_npy" / CONDITION,
                 DEPOSIT_ROOT.parent / "DataGated_npy" / CONDITION) if c.exists()),
    None)
if KINETIC_DIR is None:
    raise SystemExit(
        f"Gated data not found: DataGated_npy/{CONDITION}\n"
        f"Searched under {DEPOSIT_ROOT} and {DEPOSIT_ROOT.parent}.\n"
        "Download dopamine_paper_data_npy.zip from the CaltechDATA record\n"
        "(DOI 10.22002/g8586-gk090) and unpack it as DataGated_npy/ at the\n"
        "repository root. See DATA.md.")

# ── Channel + binning configuration ──────────────────────────────────────────
CHAN_CIT  = "Citrine FITC-A"   # FL1-A on the cytometer
CHAN_KO   = "KO525-A"          # FL7-A
CHAN_HALO = "PE-A"             # FL10-A — HALO surface label
THRESH    = 1e-3
TIMESTEP_S    = 0.00002
BIN_WIDTH_S   = 1.0
N_QUANTILES   = 8
ROLLING_S     = 10.0
PLOT_X_LIMIT_S    = 400.0
SLOPE_WINDOW_S    = (0.0, 80.0)

# ── Helpers ──────────────────────────────────────────────────────────────────
def load_npy_as_dataframe(fp):
    arr = np.load(fp, allow_pickle=True)
    if isinstance(arr, np.ndarray) and arr.dtype.names:
        return pd.DataFrame.from_records(arr)
    return pd.DataFrame(arr)

def resolve_channel(df, preferred, fallbacks=()):
    if preferred in df.columns:
        return preferred
    for name in fallbacks:
        if name in df.columns:
            return name
    raise KeyError(f"None of {(preferred, *fallbacks)!r} found in {df.columns.tolist()}")

def load_kinetic_dir(dir_path):
    files = sorted(glob.glob(str(Path(dir_path) / "*.npy")))
    if not files:
        raise FileNotFoundError(f"No .npy files in {dir_path}")
    rows = []
    for i, fp in enumerate(files):
        df = load_npy_as_dataframe(fp)
        well = Path(fp).stem.split("_")[0]   # 'A1' / 'A2' / 'A3'
        df["well"] = well
        df["file_index"] = i
        rows.append(df)
    return pd.concat(rows, ignore_index=True)

# ── Process ──────────────────────────────────────────────────────────────────
print(f"Loading from: {KINETIC_DIR}")
events = load_kinetic_dir(KINETIC_DIR)
print(f"  {len(events):,} events; wells: {sorted(events['well'].unique())}")

cit_col  = resolve_channel(events, CHAN_CIT,  fallbacks=("FL1-A", "FL1-H"))
ko_col   = resolve_channel(events, CHAN_KO,   fallbacks=("FL7-A", "FL7-H"))
halo_col = resolve_channel(events, CHAN_HALO, fallbacks=("FL10-A", "FL10-H"))
time_col = next((c for c in events.columns if "time" in c.lower()), "Time")

valid_mask = (events[cit_col] > THRESH) & (events[ko_col] > THRESH)
events.loc[valid_mask, "Cit_over_KO"] = events.loc[valid_mask, cit_col] / events.loc[valid_mask, ko_col]

events["time_rel_s"] = events.groupby("well")[time_col].transform(lambda x: (x - x.min()) * TIMESTEP_S)
well_order = events.groupby("well")["file_index"].min().sort_values().index
offsets, cum = {}, 0.0
for w in well_order:
    m = events["well"] == w
    offsets[w] = cum
    cum += events.loc[m, "time_rel_s"].max() + 5.0
events["time_stacked_s"] = events["time_rel_s"] + events["well"].map(offsets)
events["time_bin_s"] = (events["time_stacked_s"] // BIN_WIDTH_S) * BIN_WIDTH_S

valid_events = events[valid_mask & np.isfinite(events[halo_col])].copy()
q_edges = np.quantile(valid_events[halo_col], np.linspace(0, 1, N_QUANTILES + 1))
q_edges[0] -= 1e-9
labels = [f"Q{i+1}" for i in range(N_QUANTILES)]
valid_events["HALO_quantile"] = pd.cut(valid_events[halo_col], q_edges, labels=labels)

summary = (valid_events.groupby(["HALO_quantile", "time_bin_s"])
                       .agg(median_ratio=("Cit_over_KO", "median"))
                       .reset_index())
wb = max(1, int(round(ROLLING_S / BIN_WIDTH_S)))
summary["median_smooth"] = (summary.groupby("HALO_quantile")["median_ratio"]
                                   .transform(lambda s: s.rolling(wb, center=True, min_periods=1).median()))

# Initial-rate metric (linear fit on 0–80 s window)
gates = sorted(summary["HALO_quantile"].dropna().unique(), key=lambda x: int(str(x)[1:]))
metrics = []
for idx, gate in enumerate(gates):
    sub = summary[summary["HALO_quantile"] == gate].sort_values("time_bin_s")
    t, y = sub["time_bin_s"].values, sub["median_smooth"].values
    mask = (t >= SLOPE_WINDOW_S[0]) & (t <= SLOPE_WINDOW_S[1])
    slope_val = np.polyfit(t[mask], y[mask], 1)[0] if mask.sum() > 3 else np.nan
    metrics.append({
        "Gate": gate,
        "ColorIdx": 0.3 + (0.7 * idx / (N_QUANTILES - 1)),
        "InitialSlope": slope_val,
    })
metrics_df = pd.DataFrame(metrics)
metrics_df = metrics_df[~metrics_df["Gate"].isin(["Q1", "Q2"])]

# ── Figure: 17.4 cm wide, Arial 7 ────────────────────────────────────────────
WIDTH_CM = 17.4
HEIGHT_CM = 5.5

fig, (ax_kin, ax_hist, ax_met) = plt.subplots(
    1, 3,
    figsize=(cm_to_inch(WIDTH_CM), cm_to_inch(HEIGHT_CM)),
    gridspec_kw={'width_ratios': [2.5, 0.8, 1.2], 'wspace': 0.35},
)

cmap = mpl.colormaps["GnBu"]

# Panel A — kinetic traces
for idx, gate in enumerate(gates):
    sub = summary[summary["HALO_quantile"] == gate].sort_values("time_bin_s")
    color = cmap(0.3 + (0.7 * idx / (N_QUANTILES - 1)))
    ax_kin.plot(sub["time_bin_s"], sub["median_smooth"],
                color=color, lw=1.0, alpha=0.95)
ax_kin.set_xlim(0, PLOT_X_LIMIT_S)
ax_kin.set_xlabel("Time (s)", fontsize=FS)
ax_kin.set_ylabel("cAMP signal (Cit/KO)", fontsize=FS)
ax_kin.set_title("Response kinetics (HALO-DRD1, 100 µM dopamine)",
                 fontsize=FS, loc='left', pad=4)
ax_kin.tick_params(axis='both', labelsize=FS, length=2.0, pad=1.5)
for s in ('top', 'right'):
    ax_kin.spines[s].set_visible(False)

# Panel B — expression histogram
halo_data = valid_events[halo_col].clip(lower=1)
log_halo = np.log10(halo_data)
bins = np.linspace(log_halo.min(), log_halo.max(), 100)
for idx, gate in enumerate(gates):
    color = cmap(0.3 + (0.7 * idx / (N_QUANTILES - 1)))
    subset = log_halo[valid_events["HALO_quantile"] == gate]
    ax_hist.hist(subset, bins=bins, color=color,
                 histtype='stepfilled', orientation='vertical')
ax_hist.set_xlabel(f"Receptor expression\n(log₁₀ {CHAN_HALO})",
                   fontsize=FS)
ax_hist.set_ylabel("")
ax_hist.set_yticks([])
ax_hist.set_title("Expression gates", fontsize=FS, loc='left', pad=4)
ax_hist.tick_params(axis='x', labelsize=FS, length=2.0, pad=1.5)
for s in ('top', 'right', 'left'):
    ax_hist.spines[s].set_visible(False)

# Panel C — initial-rate vs gate
ax_met.plot(metrics_df["Gate"], metrics_df["InitialSlope"],
            color="gray", lw=0.8, alpha=0.5, zorder=1)
for _, row in metrics_df.iterrows():
    color = cmap(row["ColorIdx"])
    ax_met.scatter(row["Gate"], row["InitialSlope"], color=color, s=22,
                   zorder=2, edgecolor='black', linewidth=0.4)
ax_met.set_xlabel("Receptor density gate", fontsize=FS)
ax_met.set_ylabel("Initial rate (Cit/KO  s⁻¹)", fontsize=FS)
ax_met.set_title("Response velocity", fontsize=FS, loc='left', pad=4)
ax_met.tick_params(axis='both', labelsize=FS, length=2.0, pad=1.5)
for s in ('top', 'right'):
    ax_met.spines[s].set_visible(False)

fig.subplots_adjust(left=0.055, right=0.985, top=0.88, bottom=0.22)

# Panel letters (added 24 Nov 2026; the caption refers to a, b, c but the
# rendered figure carried none).
for _ax, _lab in ((ax_kin, 'a'), (ax_hist, 'b'), (ax_met, 'c')):
    _ax.annotate(_lab, xy=(0, 1), xycoords='axes fraction',
                 xytext=(-26, 12), textcoords='offset points',
                 fontweight='bold', fontsize=FS + 2, va='bottom', ha='left')

# ── Save ─────────────────────────────────────────────────────────────────────
save_panel(fig, str(HERE / 'SI_kinetics_DRD1'), formats=('svg', 'pdf', 'png'))

# Console summary
print("\nInitial slopes (Cit/KO units / s):")
print(metrics_df[["Gate", "InitialSlope"]].round(4).to_string(index=False))
print(f"\nSaved: {HERE.resolve()}/SI_kinetics_DRD1.{{svg,pdf,png}}")
