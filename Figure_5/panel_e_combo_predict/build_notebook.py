#!/usr/bin/env python3
"""Generate panel_E.ipynb — annotated walkthrough of the cold combo prediction."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / 'panel_E.ipynb'

def _split_lines(text):
    """Split text into list of lines preserving trailing newlines (ipynb format)."""
    lines = text.split('\n')
    return [l + '\n' for l in lines[:-1]] + [lines[-1]]

def md(text):
    return {
        'cell_type': 'markdown',
        'metadata': {},
        'source': _split_lines(text),
    }

def code(text):
    return {
        'cell_type': 'code',
        'metadata': {},
        'execution_count': None,
        'outputs': [],
        'source': _split_lines(text),
    }

cells = [
    md("""# Panel e — cold combo prediction (DRD1+DRD2)

**Figure 2.6 e.** Forward prediction of DRD1+SNAP-DRD2 cAMP responses across
8 siAC conditions × 2 dopamine doses (100 nM, 100 µM), as 2D heatmaps over
HALO-DRD1 expression (PE-A) × SNAP-DRD2 expression (APC-A) bins.

**The key claim of this panel:** none of the displayed combo data is in any fit.
Every model parameter is locked from independent fits — per-AC enzymatic kinetics
from DRD1-only singles (panel b), Gi sensitivities from DRD2 + 10 µM forskolin
singles (panel d, AC6-present subset only), receptor binding from Fig 2c,
sensor calibration from an independent FSK titration. The model then forward-
predicts the combinatorial DRD1+DRD2 plates.

This notebook re-runs the prediction and re-renders the figure end-to-end.
"""),

    md("""## 1 — Locked parameter provenance

| Block | Source file (in `data/`) | What it locks |
|-------|---|---|
| Per-AC enzymatic (Gs side) | `phase_d6_results.json` | V_max,i, K_m,i, m_i, b_i for AC6/7/9; b_0; γ_Gs ≈ 5.38; K_sens |
| cAMPing1 sensor | `sensor_camping1_FSK.json` | y_max ≈ 0.92, n_sens ≈ 1.85 (FSK calibration, R² ≈ 0.996) |
| DRD1 receptor binding | `Fig2c_DRD1_params.json` | Kd_DRD1, n_R_DRD1, ρ₀_DRD1 |
| DRD2 receptor binding + transducer | `Fig2c_DRD2_params.json` | Kd_DRD2, n_R_DRD2, ρ₀_DRD2, K_m_DRD2, m_DRD2 |
| Gi-side per-AC | `panel_d_gi_results_gammaLocked.json` | ε_6, ε_7, ε_9 (β = 0 locked) |

The `panel_d_gi_results_gammaLocked.json` is the cleaned panel-d Gi fit
restricted to the 4 AC6-present conditions only (WT, AC6 only, AC6+AC7,
AC6+AC9), with γ_FSK = γ_Gs = 5.38. The 3 AC6-KD'd conditions were dropped
because the per-row FSK-drift correction artifactually pins their plateaus.

A second panel-d Gi fit with γ_FSK FREE (settles at γ_FSK ≈ 1.26) is also
provided as `panel_d_gi_results.json`; the prediction script can be flipped
between the two via the `GAMMA_MODE` constant at the top.
"""),

    code("""# 0 — environment
import sys, json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

HERE = Path('.').resolve()
DATA = HERE / 'data'
SRC  = HERE / 'src'
sys.path.insert(0, str(SRC))

import figure_style as fs   # local copy, Cell Systems styling (Arial 7)
fs.apply_style()
print('matplotlib backend:', plt.get_backend())
print('font family:', plt.rcParams['font.family'])
print('default fontsize:', plt.rcParams['font.size'])
"""),

    md("""## 2 — Load locked params"""),

    code("""def _val(p):
    if isinstance(p, dict) and 'value' in p:
        return float(p['value'])
    return float(p)

# Per-AC enzymatic params (Gs side) from panel-b D6 fit
with open(DATA / 'phase_d6_results.json') as f:
    D6 = json.load(f)
P_AC = D6['params']
print('Per-AC enzymatic (panel-b D6):')
for k, v in P_AC.items():
    print(f'  {k:<10s} = {v:>8.3g}')

# Sensor (FSK calibration)
with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
print(f"\\nSensor: y_max = {SENS['y_max']:.3f}  n_sens = {SENS['n_sens']:.3f}")

# DRD1 + DRD2 binding (Fig 2c)
with open(DATA / 'Fig2c_DRD1_params.json') as f: DRD1P = json.load(f)
with open(DATA / 'Fig2c_DRD2_params.json') as f: DRD2P = json.load(f)
PD1, PD2 = DRD1P['baseline']['params'], DRD2P['baseline']['params']
print(f"\\nDRD1 binding: Kd = {_val(PD1['Kd']):.3e} M, n_R = {_val(PD1['n']):.3f}")
print(f"DRD2 binding+transducer: Kd = {_val(PD2['Kd']):.3e} M, n_R = {_val(PD2['n']):.3f}, "
      f"Km = {_val(PD2['Km']):.1f}, m = {_val(PD2['m']):.2f}")

# Gi-side params from cleaned panel-d fit
# PROVENANCE NOTE (added 30 Nov 2026, behaviour deliberately unchanged).
# This loads the 3-eps fit (eps6 1.0896, eps7 0.5500, eps9 1.4032). Supplementary
# Table 11 describes eps9 as fixed at zero for Figures 5F and 6; the published
# figures were in fact produced with the values in this file. Re-running with
# eps9 = 0 changes Figure 5F's R2 from 0.881 to 0.884 and shifts the eMSN
# plateaus in Figure 6 panels D and E; panel C is unchanged and no qualitative
# feature moves. Left as published so this code reproduces the figures exactly.
# See PARAMETER_PROVENANCE.md.
with open(DATA / 'panel_d_gi_results_gammaLocked.json') as f:
    GIFIT = json.load(f)
print(f"\\nGi-side (panel-d cleaned, γ_FSK = γ_Gs):")
for k, v in GIFIT['free_params'].items():
    print(f'  {k:<8s} = {v:>+.4f}')
print(f"  beta     = {GIFIT['locked_params']['beta']:.2f}  (locked — degenerate with ε_7 at FSK plateau)")
print(f"  γ_FSK    = {GIFIT['locked_params']['gamma_fsk']:.2f}  (locked at γ_Gs from panel b)")

# Combo data (gridded medians per condition × dose × bin)
COMBO = np.load(DATA / 'combo_data.npz')
with open(DATA / 'combo_meta.json') as f: META = json.load(f)
print(f"\\nCombo data: {len([k for k in COMBO.files if '__grid' in k])} (cond, dose) grids loaded.")
print(f"  PE-A bins: {META['N_PE']}, APC-A bins: {META['N_APC']}, "
      f"DA doses: {len(META['doses'])}")
"""),

    md("""## 3 — Model architecture

For each (PE-A bin j, APC-A bin i) at dose DA:

```
ρ_DRD1 = ρ₀ + (1−ρ₀)·DA^n_R / (DA^n_R + Kd_DRD1^n_R)            # DRD1 occupancy
D_Gs   = pea[j] · ρ_DRD1                                          # Gs drive

ρ_DRD2 = same form with DRD2 binding params                       # DRD2 occupancy
τ_DRD2 = max((apc[i] − APC_BG) · α_SNAP, 0)                       # DRD2 surface
D_drd2 = τ_DRD2 · ρ_DRD2
S_Gi   = D_drd2^m_DRD2 / (D_drd2^m_DRD2 + K_m_DRD2^m_DRD2)        # operational Gi

For each AC i ∈ {6, 7, 9}:
    cAMP_i^Gs   = b_i + V_max,i · D_Gs^m_i / (D_Gs^m_i + K_m,i^m_i)
    cAMP_i_eff  = cAMP_i^Gs · max(1 − ε_i · S_Gi, 0)              # κ-style Gi inhibition

D_total = b_0 + Σ F_i · cAMP_i_eff   with F_i = F_i_WT · retention_i^γ_Gs
y_pred  = y_max · D_total^n_sens / (D_total^n_sens + K_sens^n_sens)

# contamination correction (per-PE-A-bin, from Fig 3 v3 pipeline):
y_obs_corrected = (1 − f_contam[j]) · y_DRD1 + f_contam[j] · CONTAM_RESPONSE
```
"""),

    md("""## 4 — Render the figure

The actual figure script lives in `src/panel_E_combo_predict.py` and is fully
parameterized. We can just import and call its `main()`.
"""),

    code("""# Run the figure script (writes panel_E_combo_predict_locked.{png,svg,pdf} to bundle root)
import importlib.util
spec = importlib.util.spec_from_file_location('panel_E', SRC / 'panel_E_combo_predict.py')
panel_E = importlib.util.module_from_spec(spec)
spec.loader.exec_module(panel_E)
panel_E.main()
"""),

    code("""# Display the result inline
from IPython.display import Image, display
display(Image(filename='panel_E_combo_predict_locked.png'))
"""),

    md("""## 5 — Per-condition pooled R² (across both displayed DA doses)

Saved by the script in `data/panel_E_results_locked.json`.
"""),

    code("""with open(DATA / 'panel_E_results_locked.json') as f:
    res = json.load(f)
print(f"Pooled R² across both DA doses = {res['pooled_r2_2dose']:+.3f}")
print(f"RMS = {res['pooled_rms_2dose']:.3f}  (n = {res['n_total_2dose']})")
print()
print(f"{'Condition':<28s}  {'R² @ 100 nM':>12s}  {'R² @ 100 µM':>12s}")
for cond, by_dose in res['per_cond_per_dose_r2'].items():
    r1 = by_dose.get('DA=1e-07', float('nan'))
    r2 = by_dose.get('DA=1e-04', float('nan'))
    print(f"{cond:<28s}  {r1:>+12.3f}  {r2:>+12.3f}")
"""),

    md("""## 6 — Notes / known limitations

1. **AC9 only condition** is the weakest panel. The data signal is largely at
   the noise floor (AC6 + AC7 both KD'd, AC9 V_max ≈ 0.10 by panel b's
   reckoning), so the model correctly predicts near-zero — but small data
   structure that the model can't reproduce drags R² down.

2. **AC6+AC9 (siAC7)** at R² ~ 0.6 — model under-predicts at high DRD2 surface.
   This is the same condition that struggled in the panel-d Gi fit, suggesting
   AC7's behavior under combined Gs+Gi isn't fully captured with β = 0
   (Gβγ-on-AC7 absent from this fit).

3. **Triple KD R² < 0** — purely a metric artifact (zero variance in data); RMS
   ≈ 0.05 is the honest number.

4. **AC6-KD'd conditions on combo plates ARE included in the prediction**
   (shown in panel e). They are different from AC6-KD'd panel-d (FSK)
   conditions which were dropped from the panel-d Gi fit due to per-row
   drift-correction artifacts. On combo plates there's no FSK and no per-row
   correction, so the data is biology not artifact.

5. **β (Gβγ → AC7) locked at 0.** At FSK plateau (panel d) β is mathematically
   degenerate with ε_7 — they collapse to a single net AC7 Gi sensitivity. We
   absorb both effects into ε_7 and lock β = 0. On combo data, β could in
   principle be re-identified, but doing so would mean fitting a parameter on
   combo data and the cold-prediction story disappears.

## 7 — Reproducibility

To re-extract combo data from raw flow cytometry, run `src/extract_combo_data.py`
(needs `DataGated_npy/HALO-DRD1+SNAP-DRD2__dopamine__{baseline-siNT,siAC-knockdown}/`
in the main project tree).

To re-run the panel-d Gi fit, run `../panel_D_DRD2_doseresponse/src/fit_panel_d_gi.py`
(needs the panel-d data already extracted).

To switch γ_FSK between locked (= γ_Gs ≈ 5.38) and free (≈ 1.26), edit
`GAMMA_MODE` at the top of `src/panel_E_combo_predict.py`.
"""),
]

nb = {
    'nbformat': 4,
    'nbformat_minor': 5,
    'metadata': {
        'kernelspec': {
            'display_name': 'Python 3',
            'language': 'python',
            'name': 'python3',
        },
        'language_info': {'name': 'python', 'version': '3'},
    },
    'cells': cells,
}

with open(OUT, 'w') as f:
    json.dump(nb, f, indent=1)
print(f'Wrote {OUT}')
