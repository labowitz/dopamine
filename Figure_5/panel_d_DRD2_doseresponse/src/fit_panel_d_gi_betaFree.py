#!/usr/bin/env python3
"""
Panel d Gi-side fit — β-UNLOCKED VARIANT.

Same fit set and locked context as `fit_panel_d_gi.py` (γ_FSK locked at
γ_Gs = 5.38 from panel-b D6 fit), but **β is now a free parameter**.

Rationale: with β = 0 (locked default), the linear-superposition model
under-predicts the deeper inhibition observed in the ΔAC7 condition
(siAC7 = AC6+AC9). Removing AC7 simply removes a small Gi-inhibited
contribution; there is no positive Gβγ "rescue" term to lose, so the
plateau gap between WT and ΔAC7 cannot be reproduced.

Unlocking β re-introduces the Gβγ→AC7 potentiation term:
    c7_eff = c7 * (1 - eps7·s_gi) + β·V7·s_gi
The combination (β − ε_7) is degenerate at the FSK plateau in WT alone,
but the contrast WT-vs-siAC7 (where AC7 disappears regardless of β)
breaks the degeneracy.

Outputs (does NOT overwrite existing JSONs):
    data/panel_d_gi_results_gammaLocked_betaFree.json

Run:  python3 src/fit_panel_d_gi_betaFree.py
"""
from __future__ import annotations
import sys, json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DATA = BUNDLE / 'data'
sys.path.insert(0, str(HERE))

# Reuse helpers from the canonical fit module
from fit_panel_d_gi import (
    fractions, predict, load_panel_d_data,
    FIT_CONDS, DROPPED_CONDS, GAMMA_GS, PEA_MIN_FIT,
)

# --- Cost (β included) -----------------------------------------------------

def cost(theta, data, gamma_fsk):
    D_FSK, eps6, eps7, eps9, beta = theta
    if D_FSK <= 0 or D_FSK > 200:  return 1e10
    if not (-0.5 <= eps6 <= 1.5):   return 1e10
    if not (-1.5 <= eps7 <= 1.5):   return 1e10
    if not (-0.5 <= eps9 <= 1.5):   return 1e10
    if not (-0.5 <= beta <= 1.5):   return 1e10
    sse = 0.0
    for cond in FIT_CONDS:
        if cond not in data:
            continue
        F6, F7, F9 = fractions(cond, gamma_fsk)
        d = data[cond]
        med = d['medians']; msk = d['mask']
        pea = d['pea'];     conc = d['conc']
        for i, da in enumerate(conc):
            for j, p in enumerate(pea):
                if not msk[i, j] or not np.isfinite(med[i, j]):
                    continue
                if p < PEA_MIN_FIT:
                    continue
                y_obs = med[i, j]
                y_pred = predict(da, p, F6, F7, F9,
                                 D_FSK, eps6, eps7, eps9, beta)
                sse += (y_obs - y_pred) ** 2
    return sse

def fit(data, gamma_lock):
    seeds = []
    for d_fsk in [10.0, 30.0]:
        for e6 in [0.5, 1.0]:
            for e7 in [-0.5, 0.0, 0.3]:
                for e9 in [0.0, 0.5, 1.0]:
                    for b in [0.0, 0.3, 0.7]:
                        seeds.append([d_fsk, e6, e7, e9, b])
    best = None
    for s in seeds:
        try:
            r = minimize(cost, s, args=(data, gamma_lock),
                         method='Nelder-Mead',
                         options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 6000})
            if best is None or r.fun < best['cost']:
                best = {'cost': float(r.fun), 'theta': r.x.tolist()}
        except Exception:
            pass
    return best

def metrics(data, theta_5, gamma_fsk, conds):
    D_FSK, eps6, eps7, eps9, beta = theta_5
    obs, pred = [], []
    percond = {}
    for cond in conds:
        if cond not in data:
            continue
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
                co_p.append(predict(da, p, F6, F7, F9,
                                    D_FSK, eps6, eps7, eps9, beta))
        co_o = np.asarray(co_o); co_p = np.asarray(co_p)
        if len(co_o) > 3 and co_o.var() > 0:
            ss_res = float(np.sum((co_o - co_p) ** 2))
            ss_tot = float(np.sum((co_o - co_o.mean()) ** 2))
            r2 = 1 - ss_res / ss_tot
            rms = float(np.sqrt(np.mean((co_o - co_p) ** 2)))
        else:
            r2 = float('nan')
            rms = float(np.sqrt(np.mean((co_o - co_p) ** 2))) if len(co_o) else float('nan')
        percond[cond] = {'r2': r2, 'rms': rms, 'n': int(len(co_o))}
        obs.extend(co_o.tolist()); pred.extend(co_p.tolist())
    obs = np.asarray(obs); pred = np.asarray(pred)
    if len(obs) == 0:
        return {'global_r2': float('nan'), 'global_rms': float('nan'),
                'n_total': 0, 'per_cond': percond}
    ss_res = float(np.sum((obs - pred) ** 2))
    ss_tot = float(np.sum((obs - obs.mean()) ** 2)) if obs.var() > 0 else 1.0
    return {
        'global_r2': 1 - ss_res / ss_tot,
        'global_rms': float(np.sqrt(np.mean((obs - pred) ** 2))),
        'n_total': int(len(obs)),
        'per_cond': percond,
    }

def main():
    print('=' * 78)
    print('Panel d Gi fit — β UNLOCKED (γ_FSK locked at γ_Gs = {:.3f})'.format(GAMMA_GS))
    print('=' * 78)
    data = load_panel_d_data()
    print(f'\nLoaded {len(data)} conditions')
    print(f'Fit set (AC6 INTACT, 4 conds): {FIT_CONDS}')

    best = fit(data, GAMMA_GS)
    if best is None:
        print('FIT FAILED — no valid seeds')
        return
    D_FSK, eps6, eps7, eps9, beta = best['theta']

    print(f'\nFit results:')
    print(f'  D_FSK    = {D_FSK:.3f}')
    print(f'  ε₆       = {eps6:+.3f}')
    print(f'  ε₇       = {eps7:+.3f}')
    print(f'  ε₉       = {eps9:+.3f}')
    print(f'  β        = {beta:+.3f}    ← unlocked here')
    print(f'  cost SSE = {best["cost"]:.4f}')

    fit_metrics = metrics(data, best['theta'], GAMMA_GS, FIT_CONDS)
    drop_metrics = metrics(data, best['theta'], GAMMA_GS, DROPPED_CONDS)
    print(f'\nFit-set metrics: global R² = {fit_metrics["global_r2"]:+.3f}, '
          f'RMS = {fit_metrics["global_rms"]:.3f}, n = {fit_metrics["n_total"]}')
    for cond, m in fit_metrics['per_cond'].items():
        print(f'  {cond:30}  R² = {m["r2"]:+.3f}  RMS = {m["rms"]:.3f}  n = {m["n"]}')
    print(f'\nDropped-set metrics (diagnostic only):')
    for cond, m in drop_metrics['per_cond'].items():
        print(f'  {cond:30}  R² = {m["r2"]:+.3f}  RMS = {m["rms"]:.3f}  n = {m["n"]}')

    out = {
        'gamma_mode': 'gamma_locked_beta_free',
        'free_params': {
            'D_FSK': D_FSK,
            'eps6': eps6, 'eps7': eps7, 'eps9': eps9,
            'beta': beta,
        },
        'locked_params': {
            'gamma_fsk': GAMMA_GS,
            'gamma_fsk_source': 'panel_b D6 (γ_Gs)',
        },
        'fit_conds': FIT_CONDS,
        'dropped_conds': DROPPED_CONDS,
        'fit_metrics': fit_metrics,
        'dropped_metrics_diagnostic': drop_metrics,
        'note': ('β unlocked variant. Companion to panel_d_gi_results_gammaLocked.json '
                 '(β = 0). Both kept; this one is for testing the AC7-Gβγ rescue '
                 'hypothesis without overwriting the canonical fit.'),
    }
    out_path = DATA / 'panel_d_gi_results_gammaLocked_betaFree.json'
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f'\n→ {out_path}')

if __name__ == '__main__':
    main()
