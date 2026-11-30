#!/usr/bin/env python3
"""
Panel d Gi-side fit — κ_K test variant.

Reuses the canonical β=0, γ_FSK = γ_Gs locked, 4-condition fit set from
fit_panel_d_gi.py, but adds ONE extra free parameter κ_K that lets the
substrate / activator K_m for AC6/7/9 shift under Gi:

    K_m,i,eff(s_gi) = K_m,i · (1 + κ_K · s_gi)         (shared across i = 6,7,9)

Then ε_i still does the V_max scale-down on top:

    c_i_with_shifted_Km(D_gs) = b_i + V_max,i · D_gs^m_i
                                 / (D_gs^m_i + (K_m,i·(1 + κ_K·s_gi))^m_i)
    c_i,e = c_i_with_shifted_Km · (1 - ε_i · s_gi)

Bounds on ε's are tightened to biologically sensible [≲ 1] (>1 means
>100% Gi inhibition, unphysical) so the optimizer can't trade ε off the
end against κ_K.

Reports 5-param vs 4-param (κ_K = 0) AIC + LRT.

Outputs:
    data/panel_d_gi_results_kappaK.json   — 5-param fit + comparison
"""
from __future__ import annotations
import json
import numpy as np
from pathlib import Path
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

# Reuse all locked params + helpers from the canonical fit module.
from fit_panel_d_gi import (
    B0, B6, B7, B9,
    V6, V7, V9,
    K6, K7, K9,
    M6, M7, M9,
    GAMMA_GS,
    FIT_CONDS, DROPPED_CONDS,
    PEA_MIN_FIT,
    QPCR_RETAIN,
    fractions, s_gi_op, sensor, hill,
)

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DATA = BUNDLE / 'data'

# Load the canonical (v2) cache — output of `Fig2_6/_shared_extraction/`,
# methodologically Fig 2_4a-consistent (per-date rescaling, anchor → 1.0).
# This is the same data frame in which the upstream locked Fig 2c DRD2 Kd
# was fit, so model and data are internally consistent.
def load_panel_d_data():
    cache_path = DATA / 'panel_4b_drd2fsk.npz'
    d = np.load(cache_path, allow_pickle=True)
    out = {}
    for cond in QPCR_RETAIN.keys():
        if f'{cond}__medians' not in d.files:
            continue
        out[cond] = {
            'medians': np.asarray(d[f'{cond}__medians']),
            'mask':    np.asarray(d[f'{cond}__mask']),
            'sems':    np.asarray(d[f'{cond}__sems']) if f'{cond}__sems' in d.files else None,
            'pea':     np.asarray(d[f'{cond}__pea_centres']),
            'conc':    np.asarray(d[f'{cond}__conc']),
        }
    return out, str(cache_path.name)

# --- Modified prediction with κ_K --------------------------------------------

def predict_kappa(DA, pea, F6, F7, F9, D_FSK, eps6, eps7, eps9, kappa_K):
    s_gi = s_gi_op(DA, pea)
    Km_shift = max(1.0 + kappa_K * s_gi, 1e-6)

    # Reference: FSK only, no Gi → original K_m's
    c6_ref = B6 + V6 * hill(D_FSK, K6, M6)
    c7_ref = B7 + V7 * hill(D_FSK, K7, M7)
    c9_ref = B9 + V9 * hill(D_FSK, K9, M9)
    D_ref = B0 + F6 * c6_ref + F7 * c7_ref + F9 * c9_ref
    y_ref = sensor(D_ref)
    if y_ref <= 0:
        return 1.0

    # Test: shifted-K_m AC kinetics, then ε scale-down on V_max
    c6_g = B6 + V6 * hill(D_FSK, K6 * Km_shift, M6)
    c7_g = B7 + V7 * hill(D_FSK, K7 * Km_shift, M7)
    c9_g = B9 + V9 * hill(D_FSK, K9 * Km_shift, M9)
    c6e = c6_g * max(1 - eps6 * s_gi, 0.0)
    c7e = c7_g * max(1 - eps7 * s_gi, 0.0)
    c9e = c9_g * max(1 - eps9 * s_gi, 0.0)
    D_test = B0 + F6 * c6e + F7 * c7e + F9 * c9e
    return sensor(D_test) / y_ref

# --- Cost / fit / metrics ----------------------------------------------------

def cost(theta, data, gamma_fsk):
    D_FSK, eps6, eps7, eps9, kappa_K = theta
    if D_FSK <= 0 or D_FSK > 200: return 1e10
    if not (-0.2 <= eps6 <= 1.05): return 1e10
    if not (-1.0 <= eps7 <= 1.05): return 1e10
    if not (-0.2 <= eps9 <= 1.05): return 1e10
    if not (-0.95 <= kappa_K <= 20.0): return 1e10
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
                y_pred = predict_kappa(da, p, F6, F7, F9,
                                       D_FSK, eps6, eps7, eps9, kappa_K)
                sse += (med[i, j] - y_pred) ** 2
    return sse

def fit(data, gamma_lock):
    seeds = []
    for d_fsk in [10.0, 30.0]:
        for e6 in [0.7, 1.0]:
            for e7 in [0.0, 0.5]:
                for e9 in [0.5, 1.0]:
                    for kK in [-0.3, 0.0, 1.0, 5.0]:
                        seeds.append([d_fsk, e6, e7, e9, kK])
    best = None
    for s in seeds:
        try:
            r = minimize(cost, s, args=(data, gamma_lock),
                         method='Nelder-Mead',
                         options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 1500})
            if best is None or r.fun < best['cost']:
                best = {'cost': float(r.fun), 'theta': r.x.tolist()}
        except Exception:
            pass
    return best

def metrics(data, theta, gamma_fsk, conds):
    D_FSK, eps6, eps7, eps9, kappa_K = theta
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
                co_p.append(predict_kappa(da, p, F6, F7, F9,
                                          D_FSK, eps6, eps7, eps9, kappa_K))
        co_o = np.asarray(co_o); co_p = np.asarray(co_p)
        if len(co_o) > 3 and co_o.var() > 0:
            r2 = 1 - float(np.sum((co_o - co_p) ** 2)) \
                  / float(np.sum((co_o - co_o.mean()) ** 2))
            rms = float(np.sqrt(np.mean((co_o - co_p) ** 2)))
        else:
            r2 = float('nan')
            rms = float(np.sqrt(np.mean((co_o - co_p) ** 2))) if len(co_o) else float('nan')
        percond[cond] = {'r2': r2, 'rms': rms, 'n': int(len(co_o))}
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
    print('Panel d κ_K test — γ locked, ε bounded to [≤1.05]')
    print('=' * 78)
    data, cache_used = load_panel_d_data()
    print(f'Cache: {cache_used}  (matches what panel_4bD_drd2_v2.py plots)')

    # 5-param fit (κ_K free)
    best5 = fit(data, GAMMA_GS)
    th5 = best5['theta']
    m5 = metrics(data, th5, GAMMA_GS, FIT_CONDS)
    m5_drop = metrics(data, th5, GAMMA_GS, DROPPED_CONDS)

    # 4-param baseline: refit on the SAME cache (v3) to make comparison
    # apples-to-apples. Load-from-JSON is unreliable here because the
    # canonical canonical-pipeline JSON was fit on v2.
    def _cost4(theta4, _data, gamma):
        return cost(np.r_[theta4, 0.0], _data, gamma)
    seeds4 = []
    for d_fsk in [30.0, 100.0, 199.0]:
        for e6 in [0.7, 1.0]:
            for e7 in [0.2, 0.5, 0.9]:
                for e9 in [0.3, 0.7, 1.0]:
                    seeds4.append([d_fsk, e6, e7, e9])
    best4 = None
    for s in seeds4:
        try:
            r = minimize(_cost4, s, args=(data, GAMMA_GS),
                         method='Nelder-Mead',
                         options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 1500})
            if best4 is None or r.fun < best4['cost']:
                best4 = {'cost': float(r.fun), 'theta': r.x.tolist()}
        except Exception:
            pass
    th4 = best4['theta'] + [0.0]
    m4 = metrics(data, th4, GAMMA_GS, FIT_CONDS)

    # AIC + LRT
    n = m5['n_total']
    sse4, sse5 = m4['sse'], m5['sse']
    aic4 = 2*4 + n*np.log(sse4/n) + n*(1 + np.log(2*np.pi))
    aic5 = 2*5 + n*np.log(sse5/n) + n*(1 + np.log(2*np.pi))
    chi2 = n * np.log(sse4 / sse5) if sse5 > 0 else 0
    p = float(chi2_dist.sf(chi2, df=1))

    print(f'\n5-param fit (κ_K free, γ_FSK={GAMMA_GS:.3f} locked):')
    print(f'  D_FSK = {th5[0]:.3f}')
    print(f'  ε₆ = {th5[1]:+.4f}   ε₇ = {th5[2]:+.4f}   ε₉ = {th5[3]:+.4f}')
    print(f'  κ_K = {th5[4]:+.4f}    ← NEW (Gi-mode K_m shift)')
    print(f'  Fit-set R² = {m5["global_r2"]:+.4f}, '
          f'RMS = {m5["global_rms"]:.4f}, n = {m5["n_total"]}')
    for cond, mc in m5['per_cond'].items():
        print(f'    {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  n = {mc["n"]}')

    print(f'\n4-param baseline (κ_K = 0, from panel_d_gi_results_gammaLocked.json):')
    print(f'  D_FSK = {th4[0]:.3f}  ε₆ = {th4[1]:+.4f}  '
          f'ε₇ = {th4[2]:+.4f}  ε₉ = {th4[3]:+.4f}')
    print(f'  Fit-set R² = {m4["global_r2"]:+.4f}, RMS = {m4["global_rms"]:.4f}')

    print('\n' + '=' * 60)
    print('Comparison')
    print('=' * 60)
    print(f'  4-param  SSE = {sse4:.4f}  AIC = {aic4:.2f}')
    print(f'  5-param  SSE = {sse5:.4f}  AIC = {aic5:.2f}')
    print(f'  ΔSSE         = {sse4 - sse5:+.4f}  ({100*(sse4-sse5)/sse4:+.2f}%)')
    print(f'  ΔAIC (5−4)   = {aic5 - aic4:+.3f}')
    print(f'  LRT χ² = {chi2:.3f}, df=1, p = {p:.4f}    '
          f'({"κ_K significant" if p < 0.05 else "κ_K NOT significant"})')

    out = {
        'gamma_mode': 'locked_at_panel_b_with_kappaK',
        'free_params': {
            'D_FSK': th5[0], 'eps6': th5[1], 'eps7': th5[2],
            'eps9': th5[3], 'kappa_K': th5[4],
        },
        'locked_params': {
            'gamma_fsk': GAMMA_GS,
            'beta': 0.0,
            'gamma_fsk_source': 'panel_b D6 (γ_Gs)',
        },
        'fit_conds': FIT_CONDS,
        'dropped_conds': DROPPED_CONDS,
        'fit_metrics': m5,
        'dropped_metrics_diagnostic': m5_drop,
        'baseline_4param_loaded_from': 'panel_d_gi_results_gammaLocked.json',
        'baseline_4param_metrics': m4,
        'comparison': {
            'AIC_4param': aic4, 'AIC_5param': aic5,
            'delta_AIC_5_minus_4': aic5 - aic4,
            'delta_SSE': sse4 - sse5,
            'LRT_chi2': float(chi2), 'LRT_df': 1, 'LRT_p': p,
        },
        'note': ('κ_K shifts K_m,i for all 3 ACs simultaneously under Gi: '
                 'K_m,eff = K_m · (1 + κ_K · s_gi). ε bounded to ≤ 1.05 '
                 '(biologically sensible — values >1 imply >100% inhibition).'),
    }
    out_path = DATA / 'panel_d_gi_results_kappaK.json'
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f'\n→ {out_path}')

if __name__ == '__main__':
    main()
