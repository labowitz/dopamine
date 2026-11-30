#!/usr/bin/env python3
"""
Panel d Gi-side fit — 2-ε VARIANT (ε_6 + ε_7 free, ε_9 = 0 locked).

Motivation: panel-b's fit gives V_max,9 = 0.106 (at lower bound). AC9's
contribution to the FSK plateau is therefore F_9·V_max,9 ≈ 0.024,
about 1.7% of AC6's contribution. With AC9 contributing essentially nothing,
ε_9 (its Gi inhibition coefficient) cannot be identified from the data —
multiplying near-zero by ε_9 leaves SSE unchanged in the ε_9 direction.
The 3-ε fit shows this directly: ε_9 hits an unphysical 1.38 (>100%
inhibition) just because the optimizer parks it at the bound.

The clean fix is to lock ε_9 = 0 explicitly. AC9 is then a passive
contributor to the FSK plateau (small) but isn't subject to a Gi knob the
data can't pin. The remaining 2 free Gi knobs (ε_6, ε_7) are both
identifiable since AC6 and AC7 have meaningful F·V contributions.

Distinct from AC6-only (ε_7 = ε_9 = 0), which is a stronger biological
hypothesis. Here ε_7 stays free to absorb whatever direct-Gi-on-AC7 or
βγ-rescue effect lives in the data, while ε_9 is dropped on
identifiability grounds rather than biology.

Free params (3): D_FSK, ε_6, ε_7   (γ_FSK locked at panel-b γ_Gs)
Locked: ε_9 = 0, β = 0, γ_FSK = γ_Gs, all panel-b enzymatic params,
        sensor calibration, DRD2 binding from Fig 2c.

Outputs:
    data/panel_d_gi_results_2eps.json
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
DATA = HERE.parent / 'data'

def predict_2eps(DA, pea, F6, F7, F9, D_FSK, eps6, eps7):
    """ε_9 = 0 hard-coded. ε_6 inhibits AC6, ε_7 inhibits AC7, AC9 untouched."""
    s_gi = s_gi_op(DA, pea)
    c6 = B6 + V6 * hill(D_FSK, K6, M6)
    c7 = B7 + V7 * hill(D_FSK, K7, M7)
    c9 = B9 + V9 * hill(D_FSK, K9, M9)
    D_ref = B0 + F6 * c6 + F7 * c7 + F9 * c9
    y_ref = sensor(D_ref)
    if y_ref <= 0:
        return 1.0
    c6e = c6 * max(1 - eps6 * s_gi, 0.0)
    c7e = c7 * max(1 - eps7 * s_gi, 0.0)
    # AC9: no Gi modulation (ε_9 = 0 locked on identifiability grounds)
    D_test = B0 + F6 * c6e + F7 * c7e + F9 * c9
    return sensor(D_test) / y_ref

def cost(theta, data, gamma_fsk):
    D_FSK, eps6, eps7 = theta
    if D_FSK <= 0 or D_FSK > 200: return 1e10
    if not (0.0 <= eps6 <= 1.05): return 1e10
    if not (-1.0 <= eps7 <= 1.05): return 1e10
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
                y_pred = predict_2eps(da, p, F6, F7, F9, D_FSK, eps6, eps7)
                sse += (med[i, j] - y_pred) ** 2
    return sse

def fit(data, gamma_lock):
    seeds = []
    for d_fsk in [3.0, 30.0, 100.0]:
        for e6 in [0.3, 0.7, 1.0]:
            for e7 in [-0.3, 0.0, 0.5, 0.9]:
                seeds.append([d_fsk, e6, e7])
    best = None
    for s in seeds:
        try:
            r = minimize(cost, s, args=(data, gamma_lock),
                         method='Nelder-Mead',
                         options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 2000})
            if best is None or r.fun < best['cost']:
                best = {'cost': float(r.fun), 'theta': r.x.tolist()}
        except Exception:
            pass
    return best

def metrics(data, theta, gamma_fsk, conds):
    D_FSK, eps6, eps7 = theta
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
                co_p.append(predict_2eps(da, p, F6, F7, F9, D_FSK, eps6, eps7))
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
    print('Panel d 2-ε Gi fit — ε_6 + ε_7 free, ε_9 = 0 locked')
    print(f'γ_FSK = γ_Gs = {GAMMA_GS:.3f} locked')
    print('=' * 78)
    data = load_panel_d_data()
    best = fit(data, GAMMA_GS)
    if best is None:
        print('FIT FAILED'); return
    th = best['theta']
    m_fit  = metrics(data, th, GAMMA_GS, FIT_CONDS)
    m_drop = metrics(data, th, GAMMA_GS, DROPPED_CONDS)

    print(f'\nFit values:')
    print(f'  D_FSK = {th[0]:.3f}')
    print(f'  ε_6   = {th[1]:+.4f}')
    print(f'  ε_7   = {th[2]:+.4f}')
    print(f'  ε_9   = 0  (locked — AC9 contribution too small to identify)')
    print(f'\nFit-set metrics:')
    print(f'  Global R² = {m_fit["global_r2"]:+.4f}, RMS = {m_fit["global_rms"]:.4f}')
    for cond, mc in m_fit['per_cond'].items():
        flag = ''
        if abs(mc['mean_resid_obs_minus_pred']) > 0.05:
            flag = '  ← systematic offset'
        print(f'  {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  '
              f'⟨resid⟩ = {mc["mean_resid_obs_minus_pred"]:+.3f}{flag}')
    print(f'\nDropped-set metrics (diagnostic):')
    for cond, mc in m_drop['per_cond'].items():
        print(f'  {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}')

    out = {
        'model': '2-ε Gi inhibition (ε_9 = 0 locked on identifiability grounds)',
        'free_params': {'D_FSK': th[0], 'eps6': th[1], 'eps7': th[2]},
        'locked_params': {
            'eps9': 0.0,
            'beta': 0.0,
            'gamma_fsk': GAMMA_GS,
            'gamma_fsk_source': 'panel_b D6 (γ_Gs)',
        },
        'fit_conds': FIT_CONDS,
        'dropped_conds': DROPPED_CONDS,
        'fit_metrics': m_fit,
        'dropped_metrics_diagnostic': m_drop,
        'rationale': (
            'V_max,9 = 0.106 in panel-b fit (at lower bound), so AC9 '
            'contributes ~1.7% of total cAMP (F_9·V_max,9 ≈ 0.024 vs '
            'F_6·V_max,6 ≈ 1.31). The cost surface is flat in the ε_9 '
            'direction; the 3-ε fit parks ε_9 at the upper bound (1.38 '
            '= unphysical >100% inhibition) without affecting SSE. '
            'Locking ε_9 = 0 removes this phantom parameter while '
            'keeping the AC9 contribution to the FSK plateau intact.'
        ),
    }
    with open(DATA / 'panel_d_gi_results_2eps.json', 'w') as f:
        json.dump(out, f, indent=2)
    print(f'\n→ {DATA / "panel_d_gi_results_2eps.json"}')

if __name__ == '__main__':
    main()
