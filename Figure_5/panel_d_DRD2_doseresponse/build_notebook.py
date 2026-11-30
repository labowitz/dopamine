#!/usr/bin/env python3
"""Build panel_D.ipynb — annotated notebook for thesis Fig 2.6 panel d."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
NB = HERE / 'panel_D.ipynb'

def _split_lines(text):
    lines = text.split('\n')
    return [ln + '\n' for ln in lines[:-1]] + [lines[-1]]

def md(text):
    return {'cell_type': 'markdown', 'metadata': {}, 'source': _split_lines(text)}

def code(text):
    return {'cell_type': 'code', 'execution_count': None, 'metadata': {},
            'source': _split_lines(text), 'outputs': []}

cells = [
    md("""# Thesis Figure 2.6 — Panel d (DRD2 + 10 µM forskolin + siAC)

DRD2 (Gi-coupled) co-expressed with constitutive 10 µM forskolin to provide a
Gs-driven cAMP plateau that DRD2 can inhibit upon dopamine binding.

This notebook reproduces the figure end-to-end from cached processed data.
No raw flow cytometry files needed.

**Two views (one figure, side by side):**

- **Left**: TRULY RAW Cit/KO ratios (no normalization, no drift correction).
  Shows the dramatic loss of FSK-induced cAMP elevation when AC6 is knocked
  down — the FSK platform that DRD2 normally inhibits collapses.
- **Right**: per-PE-A bin dose-response for WT vs ΔAC7, normalized to
  own-vehicle (DA=0). Warm/orange colormap for WT, cool/blue for ΔAC7.
  ΔAC7 dips deeper than WT at every matched DRD2 expression level — the
  Gβγ-buffer story. **Smooth lines = model fit**, points = data.

**Panel-d Gi-side fit (cleaned, re-runnable below).** Locks per-AC enzymatic
params (V_max, K_m, m, b for AC6/7/9) from panel-b D6 fit, sensor calibration,
and DRD2 binding (all in `data/`). Free params: ε_6, ε_7, ε_9, D_FSK.
β = 0 (mathematically degenerate with ε_7 at FSK plateau).

**Cleaning step:** the 3 AC6-knockdown conditions (AC9 only, AC7+AC9, Triple)
are dropped from the fit because the per-row FSK-drift correction artifactually
pins their plateaus to ~1.0 (the FSK signal collapses without AC6, so the
correction is normalizing noise). Fit set: WT, AC6 only, AC6+AC7, AC6+AC9.
"""),

    md("""## 1 — Bundle structure (fully self-contained)

```
panel_D_DRD2_doseresponse/
├── README.md
├── panel_D.ipynb                      ← this notebook
├── build_notebook.py
├── panel_4bD_drd2_v2.{png,svg,pdf}    ← main figure
├── panel_d_model_fit.{png,svg,pdf}    ← Gi-fit validation across all 7 conds
│
├── data/                              ← all locked params + cached data
│   ├── panel_4b_drd2fsk.npz            ← normalized + drift-corrected medians
│   ├── panel_4b_drd2fsk_raw.npz        ← TRULY raw Cit/KO medians
│   ├── panel_4b_meta.json              ← REPORTER_BG, DENOM
│   ├── panel_d_gi_results.json         ← cleaned Gi fit (γ_FSK free)
│   ├── panel_d_gi_results_gammaLocked.json  ← cleaned Gi fit (γ_FSK = γ_Gs)
│   ├── panel_d_gi_results_kappaK.json  ← κ_K test variant (Gi-mode K_m shift)
│   ├── phase_d6_results.json           ← per-AC enzymatic params (panel b)
│   ├── sensor_camping1_FSK.json        ← cAMPing1 sensor calibration
│   └── Fig2c_DRD2_params.json          ← DRD2 receptor binding + transducer
│
└── src/
    ├── figure_style.py                 ← Cell Systems styling (Arial 7pt)
    ├── fit_panel_d_gi.py               ← canonical Gi-side fit (β=0)
    ├── fit_panel_d_gi_betaFree.py      ← β-free variant (degenerate with ε₇)
    ├── fit_panel_d_gi_kappaK.py        ← κ_K test (Gi-mode K_m shift, ε bounded)
    └── panel_4bD_drd2_v2.py            ← main 2-panel figure script
                                          (right panel reads κ_K fit JSON)
```
"""),

    md("""## 2 — Imports & paths"""),

    code("""import json, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

HERE = Path('.').resolve()
DATA = HERE / 'data'
SRC  = HERE / 'src'
sys.path.insert(0, str(SRC))

import figure_style as fs   # local Cell Systems styling (Arial 7pt)
fs.apply_style()
print('font:', plt.rcParams['font.family'], '|', 'size:', plt.rcParams['font.size'])
"""),

    md("""## 3 — Load locked params + the cleaned Gi fit"""),

    code("""# Per-AC enzymatic params from panel-b D6 fit (Gs side, locked)
with open(DATA / 'phase_d6_results.json') as f:
    D6 = json.load(f)
P_AC = D6['params']
print('Per-AC enzymatic (panel-b D6):')
for k, v in P_AC.items():
    print(f'  {k:<10s} = {v:>9.3g}')

# Sensor params (locked from FSK titration calibration)
with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
print(f"\\nSensor: y_max = {SENS['y_max']:.3f}, n_sens = {SENS['n_sens']:.3f}, "
      f"R² = {SENS['r2']:.3f}")

# DRD2 binding (locked from Fig 2c operational fit)
with open(DATA / 'Fig2c_DRD2_params.json') as f:
    DRD2P = json.load(f)['baseline']['params']
def _v(p): return p['value'] if isinstance(p, dict) else p
print(f"\\nDRD2: Kd = {_v(DRD2P['Kd']):.3e} M, n_R = {_v(DRD2P['n']):.3f}, "
      f"Km = {_v(DRD2P['Km']):.1f}, m = {_v(DRD2P['m']):.2f}")

# κ_K test variant — what panel_4bD_drd2_v2 actually plots on the right panel.
# Adds one extra free parameter (κ_K) for a Gi-mode K_m shift on top of the
# canonical β=0 fit. ε bounded to ≤1.05 (biologically sensible).
with open(DATA / 'panel_d_gi_results_kappaK.json') as f:
    GIFIT = json.load(f)
print(f"\\nGi-side κ_K test (right-panel curves use this fit):")
for k, v in GIFIT['free_params'].items():
    print(f'  {k:<8s} = {v:>+.4f}')
print(f"  beta     = {GIFIT['locked_params']['beta']:.2f}  (locked — degenerate with ε_7)")
print(f"  Fit set R² = {GIFIT['fit_metrics']['global_r2']:+.3f}  "
      f"(WT, AC6 only, AC6+AC7, AC6+AC9)")
cmp = GIFIT.get('comparison', {})
if cmp:
    print(f"\\n  vs canonical 4-param baseline:")
    print(f"    ΔAIC (5-4)   = {cmp['delta_AIC_5_minus_4']:+.2f}")
    print(f"    LRT χ², df=1, p = {cmp['LRT_chi2']:.2f}, {cmp['LRT_p']:.4f}")
    sig = 'significant' if cmp['LRT_p'] < 0.05 else 'NOT significant'
    print(f"    κ_K is {sig}; the absolute value ({GIFIT['free_params']['kappa_K']:+.3f}) "
          f"is small")
    print(f"    interpretation: the multiplicative-V_max-only assumption is "
          f"approximately correct.")
"""),

    md("""## 4 — Re-fit Gi parameters (optional — already saved in `data/`)

The Gi fits can be re-run from raw cached data via:

- `src/fit_panel_d_gi.py` — canonical β=0 fit (4 free params)
- `src/fit_panel_d_gi_betaFree.py` — β-free variant (5 params, β degenerate with ε₇)
- `src/fit_panel_d_gi_kappaK.py` — κ_K test (5 params, K_m shift under Gi)

These populate `data/panel_d_gi_results*.json`. The right panel of the main
figure reads `panel_d_gi_results_kappaK.json` by default.
"""),

    code("""# Uncomment the next line(s) to re-run the Gi fits:
# !python3 src/fit_panel_d_gi.py
# !python3 src/fit_panel_d_gi_kappaK.py
"""),

    md("""## 5 — Render the main figure (data + model overlay on right panel)"""),

    code("""import importlib.util
spec = importlib.util.spec_from_file_location('panel_4bD_drd2_v2',
                                              SRC / 'panel_4bD_drd2_v2.py')
panel_d = importlib.util.module_from_spec(spec)
spec.loader.exec_module(panel_d)
panel_d.main()
"""),

    code("""from IPython.display import Image, display
display(Image(filename='panel_4bD_drd2_v2.png'))
"""),

    md("""## 6 — Optional: Gi fit validation across all 7 conditions

Diagnostic figure showing the fitted model on every condition (including
the 3 AC6-KD'd ones excluded from the fit). Lives as a thesis SI panel at
`../SI/SI_panel_d_model_fit/`.
"""),

    code("""SI_FIT = HERE.parent / 'SI' / 'SI_panel_d_model_fit'
if (SI_FIT / 'src' / 'panel_d_model_fit.py').exists():
    spec = importlib.util.spec_from_file_location(
        'panel_d_model_fit', SI_FIT / 'src' / 'panel_d_model_fit.py')
    mfit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mfit)
    mfit.main()
    display(Image(filename=str(SI_FIT / 'panel_d_model_fit.png')))
else:
    print('SI script not found — skipping. (See ../SI/SI_panel_d_model_fit/)')
"""),

    md("""## 7 — Notes & caveats

1. **Right-panel model curves use the κ_K test fit** (`panel_d_gi_results_kappaK.json`).
   Differs from the canonical β=0 fit only by adding one extra free parameter
   κ_K that lets K_m,i shift under Gi. The fit returns κ_K ≈ −0.04 (essentially
   zero, ΔAIC = −3 vs canonical 4-param), so the multiplicative-V_max-only
   assumption is approximately correct. The script
   `fit_panel_d_gi_kappaK.py` writes both the 5-param fit and the 4-param
   comparison metrics into the same JSON.

2. **ε's were fit on the 4 AC6-present conditions only.**  AC6-KD'd
   conditions (AC9 only, AC7+AC9, Triple) are excluded because per-row
   FSK-drift correction artifactually pins their plateaus to ~1.0 — there's
   no FSK signal to anchor against when AC6 is gone, so the correction
   normalizes noise to noise.

3. **β (Gβγ → AC7) locked at 0.**  Mathematically degenerate with ε_7 at FSK
   plateau (`c7·(1−ε_7·S) + β·V_7·S` collapses to a single net coefficient
   along a flat direction). The β-free fit
   (`fit_panel_d_gi_betaFree.py`) achieves identical RMS (β = −0.09,
   ε_7 = −0.05) but slides along the degeneracy. Net AC7 effect is absorbed
   into ε_7 in the canonical fit. Resolving β from ε_7 requires an
   independent V_max,7 measurement (e.g. AC7-only + DRD2 + DA + FSK
   condition, currently not measured).

4. **γ_FSK choice.**  The default fit locks γ_FSK = γ_Gs = 5.38 (panel-b
   value). A free-γ alternative (γ_FSK ≈ 1.26) is also saved as
   `panel_d_gi_results.json`; both were tried and are nearly equivalent at
   the prediction level (panel e R² 0.876 vs 0.869).

5. **Re-extraction from raw flow** requires
   `DataGated_npy/HALO-DRD2__dopamine__baseline-siNT+forskolin/` and
   `DataGated_npy/HALO-DRD2__dopamine__siAC-knockdown+forskolin/`. The
   cached `panel_4b_drd2fsk*.npz` were extracted via the canonical pipeline
   in `Fig2_6/_shared_extraction/` (or
   `src/extract_panel_d_raw.py` for the per-plate v3 variant).
"""),
]

nb = {
    'nbformat': 4, 'nbformat_minor': 5,
    'metadata': {
        'kernelspec': {'display_name': 'Python 3', 'language': 'python', 'name': 'python3'},
        'language_info': {'name': 'python', 'version': '3'},
    },
    'cells': cells,
}

with open(NB, 'w') as f:
    json.dump(nb, f, indent=1)
print(f'Wrote {NB}')
