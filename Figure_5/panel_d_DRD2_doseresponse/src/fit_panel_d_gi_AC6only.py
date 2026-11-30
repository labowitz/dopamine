#!/usr/bin/env python3
"""
Panel d Gi-side fit — AC6-ONLY VARIANT.

Biological rationale: AC6 is the canonical Gαi target (Sunahara/Dessauer/
Gilman 1996). AC2/4/7 are not directly Gαi-inhibited; they're potentiated
by Gβγ released from the same Gi heterotrimer. AC9 has weak/disputed Gαi
sensitivity (mostly Ca²⁺/calcineurin-regulated). The parsimonious
hypothesis: ε_6 is the only direct-inhibition Gi coefficient that's
non-zero. ε_7 = ε_9 = 0 as a biological constraint.

This is a STRONGER hypothesis than fit_panel_d_gi.py (which leaves all
three ε's free). If WT, AC6 only, AC6+AC7, AC6+AC9 all fit with one ε_6
+ free γ_FSK, the 2-parameter mechanistic model captures DRD2-Gi-AC6
inhibition. If ΔAC7 systematically deviates while the others match, the
residual localizes the AC7-specific signal — most plausibly Gβγ
potentiation of AC7 in WT that's lost when AC7 is knocked down.

Free params (2): D_FSK, ε_6, γ_FSK
Locked: everything else from upstream calibrations.
   - Per-AC enzymatic (V_max, K_m, m, b for AC6/7/9): from panel b D6
   - Sensor (y_max, n_sens): from FSK calibration
   - DRD2 binding (Kd, n_R, ρ_0, K_m, m): from Fig 2c baseline DRD2+FSK
   - β = 0 (Gβγ → AC7 not in this model)

Limitations / assumptions to flag:
   1. V_max,7 from panel b hit upper bound (10) — most uncertain locked param.
      The ΔAC7 prediction depth depends on F_7·V_max,7 in the FSK plateau
      denominator. If V_max,7 is over-estimated, ΔAC7 deviation gets larger.
   2. γ_FSK = panel-b γ_Gs (5.38) over-aggressively zeros residual AC retention
      (e.g., 0.38^5.38 ≈ 0.005). γ_FSK free here lands closer to 1.26 in
      previous fits (preserves residual AC7 in ΔAC7).
   3. Locked DRD2 Kd = 257 nM from Fig 2c baseline; assumes it transfers to
      siAC + DRD2 + FSK conditions.
   4. AC9 Gαi sensitivity is debated. Setting ε_9 = 0 is the conservative
      choice; if ε_9 > 0 in reality, the model under-predicts inhibition
      depth in conditions where F_9 is large.
   5. Constitutive Gi tone at DA = 0 (if any) is absorbed into the
      own-vehicle normalization the data uses.

Outputs:
    data/panel_d_gi_results_AC6only.json
"""
from __future__ import annotations
import json
import numpy as np
from pathlib import Path
from scipy.optimize import minimize

from fit_panel_d_gi import (
    B0, B6, B7, B9,
    V6, V7, V9,
    K6, K7, K9,
    M6, M7, M9,
    GAMMA_GS,
    FIT_CONDS, DROPPED_CONDS,
    PEA_MIN_FIT,
    fractions, s_gi_op, sensor, hill,
    load_panel_d_data,
)

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DATA = BUNDLE / 'data'

# --- Modified prediction: ε_7 = ε_9 = 0 enforced ----------------------------

def predict_ac6only(DA, pea, F6, F7, F9, D_FSK, eps6):
    """Same shape as fit_panel_d_gi.predict(), but with ε_7 = ε_9 = 0
    hard-coded. Only AC6 receives multiplicative Gi inhibition; AC7 and
    AC9 contribute to FSK plateau but are not Gi-inhibited."""
    s_gi = s_gi_op(DA, pea)

    c6 = B6 + V6 * hill(D_FSK, K6, M6)
    c7 = B7 + V7 * hill(D_FSK, K7, M7)
    c9 = B9 + V9 * hill(D_FSK, K9, M9)

    # FSK-only reference (no Gi)
    D_ref = B0 + F6 * c6 + F7 * c7 + F9 * c9
    y_ref = sensor(D_ref)
    if y_ref <= 0:
        return 1.0

    # Gi modulation: only AC6 inhibited
    c6e = c6 * max(1 - eps6 * s_gi, 0.0)
    D_test = B0 + F6 * c6e + F7 * c7 + F9 * c9
    return sensor(D_test) / y_ref

# --- Cost / fit (γ_FSK free) -------------------------------------------------

def cost(theta, data):
    D_FSK, eps6, gamma_fsk = theta
    if D_FSK <= 0 or D_FSK > 200: return 1e10
    if not (0.0 <= eps6 <= 1.05): return 1e10
    if not (0.5 <= gamma_fsk <= 8.0): return 1e10
    sse = 0.0
    for cond in FIT_CONDS:
        if cond not in data: continue
        F6, F7, F9 = fractions(cond, gamma_fsk)
        d = data[cond]
        med = d['medians']; msk = d['mask']
        pea = d['pea']; conc = d['conc']
        for i, da in enumerate(conc):
            for j, p in enumerate(pea):
                if not msk[i, j] or not np.isfinite(med[i, j]): continue
                if p < PEA_MIN_FIT: continue
                y_pred = predict_ac6only(da, p, F6, F7, F9, D_FSK, eps6)
                sse += (med[i, j] - y_pred) ** 2
    return sse

def fit(data):
    seeds = []
    for d_fsk in [3.0, 30.0, 100.0]:
        for e6 in [0.3, 0.7, 1.0]:
            for gf in [1.0, 2.0, 5.0]:
                seeds.append([d_fsk, e6, gf])
    best = None
    for s in seeds:
        try:
            r = minimize(cost, s, args=(data,),
                         method='Nelder-Mead',
                         options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 2000})
            if best is None or r.fun < best['cost']:
                best = {'cost': float(r.fun), 'theta': r.x.tolist()}
        except Exception:
            pass
    return best

def metrics(data, theta, conds):
    D_FSK, eps6, gamma_fsk = theta
    obs, pred, percond = [], [], {}
    for cond in conds:
        if cond not in data: continue
        F6, F7, F9 = fractions(cond, gamma_fsk)
        d = data[cond]
        med = d['medians']; msk = d['mask']
        pea = d['pea']; conc = d['conc']
        co_o, co_p = [], []
        for i, da in enumerate(conc):
            for j, p in enumerate(pea):
                if not msk[i, j] or not np.isfinite(med[i, j]) or p < PEA_MIN_FIT:
                    continue
                co_o.append(med[i, j])
                co_p.append(predict_ac6only(da, p, F6, F7, F9, D_FSK, eps6))
        co_o = np.asarray(co_o); co_p = np.asarray(co_p)
        if len(co_o) > 3 and co_o.var() > 0:
            r2 = 1 - float(np.sum((co_o - co_p) ** 2)) \
                  / float(np.sum((co_o - co_o.mean()) ** 2))
            rms = float(np.sqrt(np.mean((co_o - co_p) ** 2)))
            mean_resid = float(np.mean(co_o - co_p))
        else:
            r2 = float('nan')
            rms = float(np.sqrt(np.mean((co_o - co_p) ** 2))) if len(co_o) else float('nan')
            mean_resid = float('nan')
        percond[cond] = {'r2': r2, 'rms': rms, 'n': int(len(co_o)),
                         'mean_resid_obs_minus_pred': mean_resid}
        obs.extend(co_o.tolist()); pred.extend(co_p.tolist())
    obs = np.asarray(obs); pred = np.asarray(pred)
    if len(obs) == 0:
        return {'global_r2': float('nan'), 'global_rms': float('nan'),
                'n_total': 0, 'per_cond': percond, 'sse': 0.0}
    ss_res = float(np.sum((obs - pred) ** 2))
    ss_tot = float(np.sum((obs - obs.mean()) ** 2)) if obs.var() > 0 else 1.0
    return {
        'global_r2': 1 - ss_res / ss_tot,
        'global_rms': float(np.sqrt(np.mean((obs - pred) ** 2))),
        'n_total': int(len(obs)),
        'per_cond': percond,
        'sse': ss_res,
    }

def main():
    print('=' * 78)
    print('Panel d AC6-only Gi fit — ε_6 free, ε_7 = ε_9 = 0, γ_FSK free')
    print('=' * 78)
    data = load_panel_d_data()
    print(f'Fit set ({len(FIT_CONDS)} AC6-present conds): {FIT_CONDS}')
    print(f'Locked: per-AC (V_max, K_m, m, b) from panel b D6, sensor, Fig 2c DRD2')
    print(f'        ε_7 = ε_9 = 0 (AC6 sole Gi-inhibited isoform)')

    best = fit(data)
    if best is None:
        print('FIT FAILED — no valid seeds')
        return
    theta = best['theta']
    D_FSK, eps6, gamma_fsk = theta
    m_fit = metrics(data, theta, FIT_CONDS)
    m_drop = metrics(data, theta, DROPPED_CONDS)

    print(f'\nFit results:')
    print(f'  D_FSK    = {D_FSK:.3f}')
    print(f'  ε_6      = {eps6:+.4f}    ← only free Gi coefficient')
    print(f'  γ_FSK    = {gamma_fsk:.4f}')
    print(f'  cost SSE = {best["cost"]:.4f}')

    print(f'\nFit-set metrics:')
    print(f'  Global R² = {m_fit["global_r2"]:+.4f}, '
          f'RMS = {m_fit["global_rms"]:.4f}, n = {m_fit["n_total"]}')
    for cond, mc in m_fit['per_cond'].items():
        flag = ''
        if abs(mc['mean_resid_obs_minus_pred']) > 0.05:
            flag = '  ← systematic offset'
        print(f'  {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  '
              f'n = {mc["n"]}  ⟨resid⟩ = {mc["mean_resid_obs_minus_pred"]:+.3f}{flag}')

    print(f'\nDropped-set metrics (diagnostic only — NOT in fit):')
    for cond, mc in m_drop['per_cond'].items():
        print(f'  {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  n = {mc["n"]}')

    # Compare to existing 3-ε mechanistic fit for context
    try:
        with open(DATA / 'panel_d_gi_results.json') as f:
            ref = json.load(f)
        ref_r2 = ref['fit_metrics']['global_r2']
        print(f'\nFor reference, the existing free-ε₆/₇/₉ fit '
              f'(panel_d_gi_results.json): R² = {ref_r2:+.3f}, '
              f'k=4 free params')
        print(f'This AC6-only fit: R² = {m_fit["global_r2"]:+.3f}, k=2 free params')
    except Exception:
        pass

    out = {
        'model': 'AC6-only Gi inhibition (ε_7 = ε_9 = 0 enforced)',
        'free_params': {
            'D_FSK': D_FSK, 'eps6': eps6, 'gamma_fsk': gamma_fsk,
        },
        'locked_params': {
            'eps7': 0.0, 'eps9': 0.0, 'beta': 0.0,
            'enzymatic_from': 'panel b D6 (Vmax, Km, m, b for each AC)',
            'sensor_from': 'sensor_camping1_FSK.json',
            'drd2_from': 'Fig2c_DRD2_params.json',
        },
        'fit_conds': FIT_CONDS,
        'dropped_conds': DROPPED_CONDS,
        'fit_metrics': m_fit,
        'dropped_metrics_diagnostic': m_drop,
        'biological_assumptions': [
            'AC6 is the sole Gαi-directly-inhibited isoform',
            'AC7 contributes to FSK plateau but is not Gi-inhibited',
            'AC9 has zero/negligible Gαi sensitivity',
            'Gβγ-driven AC7 potentiation is not modelled (β = 0)',
        ],
        'limitations': [
            'V_max,7 from panel b hit upper bound (10); ΔAC7 prediction depth depends on this',
            'γ_FSK is the qPCR retention exponent; freed here (defaults to ≈1.26 vs panel-b γ_Gs=5.38)',
            'Locked DRD2 Kd from Fig 2c baseline assumes transfer to siAC conditions',
            'Constitutive Gi tone absorbed into own-vehicle normalization',
        ],
    }
    out_path = DATA / 'panel_d_gi_results_AC6only.json'
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f'\n→ {out_path}')

if __name__ == '__main__':
    main()
