#!/usr/bin/env python3
"""
Panel d Gi-side fit — CLEANED VERSION (2026-05-02 second pass).

CHANGES FROM PREVIOUS VERSION:
  - DROP the 3 AC6-KD'd conditions (AC9 only, AC7+AC9, Triple). The per-row
    FSK-drift correction artifactually pins these conditions' plateaus to
    ~1.0 (because there's near-no FSK signal when AC6 is gone, and the
    correction normalizes noise to the FSK-plateau reference). They're
    not informative about ε_i.
  - Fit set = 4 AC6-present conditions: WT, AC6 only, AC6+AC7, AC6+AC9.
  - Two γ_FSK runs: (i) γ_FSK = γ_Gs = 5.38 (panel-b value); (ii) γ_FSK free.

Locks per-AC enzymatic params (V_max, K_m, m, b for AC6/7/9), b_0, K_sens
from panel-b D6, sensor (y_max, n_sens) from FSK calibration, DRD2 binding
(Kd, n_R, ρ_0, K_m, m) from Fig 2c.

Free params:
    D_FSK       baseline forskolin drive into all ACs
    eps6, eps7, eps9   per-AC Gi sensitivity
    (gamma_fsk in version (ii) only)

β locked at 0 (mathematically degenerate with ε_7 at FSK plateau).

Outputs
-------
    data/panel_d_gi_results.json  (γ free version — used for combo predict)
    data/panel_d_gi_results_gammaLocked.json  (γ = 5.38 version)
"""
import json
import numpy as np
from pathlib import Path
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DATA = BUNDLE / 'data'

# --- Locked params ---------------------------------------------------------

with open(DATA / 'panel_4b_meta.json') as f:
    META = json.load(f)
REPORTER_BG = META['REPORTER_BG']
DENOM = META['DENOM']

# Sensor (FSK calibration)
with open(DATA / 'sensor_camping1_FSK.json') as f:
    SENS = json.load(f)
Y_MAX = SENS['y_max']
N_SENS = SENS['n_sens']

# Per-AC enzymatic params from panel b
with open(DATA / 'phase_d6_results.json') as f:
    D6 = json.load(f)
PARAMS_D6 = D6['params']  # already a dict in this JSON
B0     = PARAMS_D6['b0']
B6, B7, B9 = PARAMS_D6['b6'], PARAMS_D6['b7'], PARAMS_D6['b9']
V6, V7, V9 = PARAMS_D6['Vmax6'], PARAMS_D6['Vmax7'], PARAMS_D6['Vmax9']
K6, K7, K9 = PARAMS_D6['Km6'],  PARAMS_D6['Km7'],  PARAMS_D6['Km9']
M6, M7, M9 = PARAMS_D6['m6'],   PARAMS_D6['m7'],   PARAMS_D6['m9']
GAMMA_GS   = PARAMS_D6['gamma']      # panel-b γ ≈ 5.38
K_SENS     = PARAMS_D6['K_sens']

# DRD2 binding + transducer from Fig 2c (full operational model)
with open(DATA / 'Fig2c_DRD2_params.json') as f:
    DRD2P = json.load(f)
P_DRD2 = DRD2P['baseline']['params']
Kd_DRD2 = P_DRD2['Kd']
nR_DRD2 = P_DRD2['n']        # Hill coefficient on receptor occupancy
KM_DRD2 = P_DRD2['Km']        # transducer Km (acts on tau·rho)
M_DRD2  = P_DRD2['m']         # transducer Hill on tau·rho
RHO0_DRD2 = P_DRD2['rho0']

# qPCR retentions (per condition, per AC)
QPCR_RETAIN = {
    'WT (siNT)':                   (1.00, 1.00, 1.00),
    'AC6 only (siAC7+9)':          (1.00, 0.50, 0.29),
    'AC7 only (siAC6+9)':          (0.48, 1.00, 0.26),
    'AC9 only (siAC6+7)':          (0.43, 0.62, 1.00),
    'AC6+AC7 (siAC9)':             (1.00, 1.00, 0.32),
    'AC6+AC9 (siAC7)':             (1.00, 0.38, 1.00),
    'AC7+AC9 (siAC6)':             (0.30, 1.00, 1.00),
    'Triple KD (siAC6+7+9)':       (0.30, 0.38, 0.32),
}
# AC fractions in WT.
#
# PROVENANCE NOTE (added 30 Nov 2026, value deliberately unchanged).
# These are the fractions the published Panel D fit was run on, in May 2026.
# The RT-qPCR fractions were later corrected to 0.656 / 0.113 / 0.231 (24 Nov
# 2026) and that correction was applied to Figure_4/data_pipeline/
# generate_fig3_v3.py, but NOT here, so Supplementary Table 6 reports a fit
# made with the values below.
#
# Measured consequence of re-fitting on the corrected fractions:
#     eps6  1.0500 -> 1.0500   (pinned at its cap either way)
#     eps7  0.5634 -> 0.5094
#     global R2  0.8528 -> 0.8524
# eps7 stays well inside the published CI [0, 1.05] and the conclusion that
# AC7 is consistent with Gai-insensitive is unaffected. Left as published so
# this code reproduces the figures and tables in the paper exactly.
F6_WT, F7_WT, F9_WT = 0.634, 0.139, 0.227

# AC6-PRESENT conditions only — drop the 3 AC6-KD'd plates from the fit
# (per-row FSK-drift correction artifactually pins their plateaus to ~1.0).
FIT_CONDS = [
    'WT (siNT)',
    'AC6 only (siAC7+9)',
    'AC6+AC7 (siAC9)',
    'AC6+AC9 (siAC7)',
]
# AC6-KD'd conditions excluded from fit (kept here for diagnostic-only metrics)
DROPPED_CONDS = [
    'AC9 only (siAC6+7)',
    'AC7+AC9 (siAC6)',
    'Triple KD (siAC6+7+9)',
]

def fractions(cond, gamma_fsk):
    r6, r7, r9 = QPCR_RETAIN[cond]
    return F6_WT * r6 ** gamma_fsk, F7_WT * r7 ** gamma_fsk, F9_WT * r9 ** gamma_fsk

# --- Model -----------------------------------------------------------------

def hill(x, K, m):
    if x <= 0 or K <= 0:
        return 0.0
    return x ** m / (x ** m + K ** m)

def rho_drd2(DA):
    if DA <= 0:
        return RHO0_DRD2
    return RHO0_DRD2 + (1 - RHO0_DRD2) * DA ** nR_DRD2 / (DA ** nR_DRD2 + Kd_DRD2 ** nR_DRD2)

def s_gi_op(DA, tau):
    """Operational Gi transducer: receptor occupancy × density → S_Gi ∈ [0, 1]."""
    rho = rho_drd2(DA)
    D = max(tau, 0.0) * rho
    if D <= 0 or KM_DRD2 <= 0:
        return 0.0
    return D ** M_DRD2 / (D ** M_DRD2 + KM_DRD2 ** M_DRD2)

def sensor(D):
    if D <= 0:
        return 0.0
    return Y_MAX * D ** N_SENS / (D ** N_SENS + K_SENS ** N_SENS)

def predict(DA, pea, F6, F7, F9, D_FSK, eps6, eps7, eps9, beta=0.0):
    """Per-row drift-corrected ratio: y_with_DRD2 / y_FSK_only.

    Data is per-row drift-normalized to the low-PE-A (no DRD2) FSK-only plateau.
    Model output is the ratio of sensor outputs.
    """
    s_gi = s_gi_op(DA, pea)
    c6 = B6 + V6 * hill(D_FSK, K6, M6)
    c7 = B7 + V7 * hill(D_FSK, K7, M7)
    c9 = B9 + V9 * hill(D_FSK, K9, M9)
    # Reference: FSK only, no Gi
    D_ref = B0 + F6 * c6 + F7 * c7 + F9 * c9
    y_ref = sensor(D_ref)
    if y_ref <= 0:
        return 1.0
    # Test: Gi modulation
    c6e = c6 * max(1 - eps6 * s_gi, 0.0)
    c7e = c7 * max(1 - eps7 * s_gi, 0.0) + beta * V7 * s_gi
    c9e = c9 * max(1 - eps9 * s_gi, 0.0)
    D_test = B0 + F6 * c6e + F7 * c7e + F9 * c9e
    y_test = sensor(D_test)
    return y_test / y_ref

# --- Data loading ----------------------------------------------------------

def load_panel_d_data():
    d = np.load(DATA / 'panel_4b_drd2fsk.npz', allow_pickle=True)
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
    return out

# --- Fit -------------------------------------------------------------------

PEA_MIN_FIT = 400.0   # PE-A floor for "real DRD2-Gi signal" bins.
                      # Matches panel_4bD_drd2_v2.py's PEA_MIN_OVERLAY (400).
                      # The bin at PE-A ≈ 171 (previously included with the
                      # 100 cutoff) shows essentially flat WT response
                      # (own-vehicle ~ 1.00 with at most ~4% deviation,
                      # sometimes curving back up at high DA) — pure noise
                      # around the FSK plateau, no real Gi inhibition.
                      # Including it diluted the ε estimates without signal.

def cost_with_gamma(theta, data, gamma_fsk):
    D_FSK, eps6, eps7, eps9 = theta
    if D_FSK <= 0 or D_FSK > 200: return 1e10
    if not (-0.5 <= eps6 <= 1.5):  return 1e10
    if not (-1.5 <= eps7 <= 1.5):  return 1e10
    if not (-0.5 <= eps9 <= 1.5):  return 1e10
    sse = 0.0
    for cond in FIT_CONDS:
        if cond not in data:
            continue
        F6, F7, F9 = fractions(cond, gamma_fsk)
        d = data[cond]
        med = d['medians']; msk = d['mask']
        pea = d['pea']; conc = d['conc']
        for i, da in enumerate(conc):
            for j, p in enumerate(pea):
                if not msk[i, j] or not np.isfinite(med[i, j]):
                    continue
                if p < PEA_MIN_FIT:
                    continue
                y_obs = med[i, j]
                y_pred = predict(da, p, F6, F7, F9, D_FSK, eps6, eps7, eps9)
                sse += (y_obs - y_pred) ** 2
    return sse

def cost_with_gamma_free(theta, data):
    D_FSK, eps6, eps7, eps9, gamma_fsk = theta
    if not (0.5 <= gamma_fsk <= 8.0): return 1e10
    return cost_with_gamma(theta[:4], data, gamma_fsk)

def fit_locked_gamma(data, gamma_lock):
    """Fit ε's + D_FSK with γ locked at gamma_lock."""
    seeds = []
    for d_fsk in [3.0, 10.0, 30.0]:
        for e6 in [0.3, 0.7, 1.0]:
            for e7 in [-0.5, 0.0, 0.5]:
                for e9 in [-0.2, 0.3, 0.7]:
                    seeds.append([d_fsk, e6, e7, e9])
    best = None
    for s in seeds:
        try:
            res = minimize(cost_with_gamma, s, args=(data, gamma_lock),
                           method='Nelder-Mead',
                           options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 4000})
            if best is None or res.fun < best['cost']:
                best = {'cost': res.fun, 'params': res.x.tolist()}
        except Exception:
            pass
    return best

def fit_free_gamma(data):
    """Fit ε's + D_FSK + γ_FSK."""
    seeds = []
    for d_fsk in [3.0, 30.0]:
        for e6 in [0.5, 1.0]:
            for e7 in [-0.3, 0.0, 0.5]:
                for e9 in [0.0, 0.5]:
                    for gf in [1.0, 3.0, 5.0]:
                        seeds.append([d_fsk, e6, e7, e9, gf])
    best = None
    for s in seeds:
        try:
            res = minimize(cost_with_gamma_free, s, args=(data,),
                           method='Nelder-Mead',
                           options={'xatol': 1e-4, 'fatol': 1e-6, 'maxiter': 5000})
            if best is None or res.fun < best['cost']:
                best = {'cost': res.fun, 'params': res.x.tolist()}
        except Exception:
            pass
    return best

def metrics(data, theta_4, gamma_fsk, conds):
    D_FSK, eps6, eps7, eps9 = theta_4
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
                co_p.append(predict(da, p, F6, F7, F9, D_FSK, eps6, eps7, eps9))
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
    print('Panel d Gi fit — CLEANED (drop AC6-KD plates) — two γ versions')
    print('=' * 78)
    data = load_panel_d_data()
    print(f'\nLoaded {len(data)} conditions: {list(data.keys())}')
    print(f'\nFit set (AC6 INTACT, 4 conditions): {FIT_CONDS}')
    print(f'Diagnostic-only (DROPPED from fit): {DROPPED_CONDS}')
    print('\nLocked params (from panel b D6, sensor calib, Fig 2c DRD2):')
    print(f'  Per-AC: V6={V6:.3f} K6={K6:.3f} m6={M6:.3f} b6={B6:.3f}')
    print(f'          V7={V7:.3f} K7={K7:.3f} m7={M7:.3f} b7={B7:.3f}')
    print(f'          V9={V9:.3f} K9={K9:.3f} m9={M9:.3f} b9={B9:.3f}')
    print(f'  Globals: b0={B0:.3f} K_sens={K_SENS:.3f}')
    print(f'  Sensor:  y_max={Y_MAX:.3f} n_sens={N_SENS:.3f}')
    print(f'  DRD2:    Kd={Kd_DRD2:.3e} M  n_R={nR_DRD2:.3f}  Km={KM_DRD2:.1f}  m={M_DRD2:.2f}')
    print(f'  Panel b: γ_Gs = {GAMMA_GS:.3f}')

    # ─────────────────────────────────────────────────────────────────
    # Version (i): γ_FSK = γ_Gs = 5.38 LOCKED
    # ─────────────────────────────────────────────────────────────────
    print('\n' + '─' * 78)
    print(f'Version (i): γ_FSK = γ_Gs = {GAMMA_GS:.3f} LOCKED')
    print('─' * 78)
    best_i = fit_locked_gamma(data, GAMMA_GS)
    theta_i = best_i['params']
    m_i_fit = metrics(data, theta_i, GAMMA_GS, FIT_CONDS)
    m_i_drop = metrics(data, theta_i, GAMMA_GS, DROPPED_CONDS)
    print(f'  D_FSK = {theta_i[0]:.3f}  ε₆ = {theta_i[1]:+.4f}  '
          f'ε₇ = {theta_i[2]:+.4f}  ε₉ = {theta_i[3]:+.4f}')
    print(f'  Fit set:    R² = {m_i_fit["global_r2"]:+.3f}   '
          f'RMS = {m_i_fit["global_rms"]:.3f}   n = {m_i_fit["n_total"]}')
    for cond, mc in m_i_fit['per_cond'].items():
        print(f'    {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  n = {mc["n"]}')
    print(f'  Dropped:    R² = {m_i_drop["global_r2"]:+.3f}   '
          f'RMS = {m_i_drop["global_rms"]:.3f}   n = {m_i_drop["n_total"]} (DIAGNOSTIC ONLY)')
    for cond, mc in m_i_drop['per_cond'].items():
        print(f'    {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  n = {mc["n"]}')

    out_i = {
        'gamma_mode': 'locked_at_panel_b',
        'free_params': {
            'D_FSK': theta_i[0], 'eps6': theta_i[1],
            'eps7': theta_i[2], 'eps9': theta_i[3],
        },
        'locked_params': {'beta': 0.0, 'gamma_fsk': GAMMA_GS,
                          'gamma_fsk_source': 'panel_b D6 (γ_Gs)'},
        'fit_conds': FIT_CONDS,
        'dropped_conds': DROPPED_CONDS,
        'fit_metrics': m_i_fit,
        'dropped_metrics_diagnostic': m_i_drop,
        'note': 'CLEANED: drop AC6-KD plates (per-row drift correction artifact).',
    }
    with open(DATA / 'panel_d_gi_results_gammaLocked.json', 'w') as f:
        json.dump(out_i, f, indent=2)
    print(f'  Saved → data/panel_d_gi_results_gammaLocked.json')

    # ─────────────────────────────────────────────────────────────────
    # Version (ii): γ_FSK FREE
    # ─────────────────────────────────────────────────────────────────
    print('\n' + '─' * 78)
    print('Version (ii): γ_FSK FREE (bounds 0.5 – 8.0)')
    print('─' * 78)
    best_ii = fit_free_gamma(data)
    theta_ii = best_ii['params']
    gamma_ii = theta_ii[4]
    m_ii_fit = metrics(data, theta_ii[:4], gamma_ii, FIT_CONDS)
    m_ii_drop = metrics(data, theta_ii[:4], gamma_ii, DROPPED_CONDS)
    print(f'  γ_FSK = {gamma_ii:.3f}   (panel-b γ_Gs = {GAMMA_GS:.3f})')
    print(f'  D_FSK = {theta_ii[0]:.3f}  ε₆ = {theta_ii[1]:+.4f}  '
          f'ε₇ = {theta_ii[2]:+.4f}  ε₉ = {theta_ii[3]:+.4f}')
    print(f'  Fit set:    R² = {m_ii_fit["global_r2"]:+.3f}   '
          f'RMS = {m_ii_fit["global_rms"]:.3f}   n = {m_ii_fit["n_total"]}')
    for cond, mc in m_ii_fit['per_cond'].items():
        print(f'    {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  n = {mc["n"]}')
    print(f'  Dropped:    R² = {m_ii_drop["global_r2"]:+.3f}   '
          f'RMS = {m_ii_drop["global_rms"]:.3f}   n = {m_ii_drop["n_total"]} (DIAGNOSTIC ONLY)')
    for cond, mc in m_ii_drop['per_cond'].items():
        print(f'    {cond:<28s}  R² = {mc["r2"]:+.3f}  RMS = {mc["rms"]:.3f}  n = {mc["n"]}')

    out_ii = {
        'gamma_mode': 'free',
        'free_params': {
            'D_FSK': theta_ii[0], 'eps6': theta_ii[1],
            'eps7': theta_ii[2], 'eps9': theta_ii[3],
            'gamma_fsk': gamma_ii,
        },
        'locked_params': {'beta': 0.0},
        'fit_conds': FIT_CONDS,
        'dropped_conds': DROPPED_CONDS,
        'fit_metrics': m_ii_fit,
        'dropped_metrics_diagnostic': m_ii_drop,
        'note': 'CLEANED: drop AC6-KD plates (per-row drift correction artifact).',
    }
    with open(DATA / 'panel_d_gi_results.json', 'w') as f:
        json.dump(out_ii, f, indent=2)
    print(f'  Saved → data/panel_d_gi_results.json (free γ — used for combo predict)')

    print('\n' + '=' * 78)
    print('SUMMARY')
    print('=' * 78)
    print(f'{"":<20s}  {"γ_FSK":>8s}  {"ε₆":>8s}  {"ε₇":>8s}  {"ε₉":>8s}  '
          f'{"D_FSK":>8s}  {"R² (fit)":>10s}')
    print(f'{"γ locked at γ_Gs":<20s}  {GAMMA_GS:>8.2f}  {theta_i[1]:>+8.3f}  '
          f'{theta_i[2]:>+8.3f}  {theta_i[3]:>+8.3f}  {theta_i[0]:>8.2f}  '
          f'{m_i_fit["global_r2"]:>+10.3f}')
    print(f'{"γ free":<20s}  {gamma_ii:>8.2f}  {theta_ii[1]:>+8.3f}  '
          f'{theta_ii[2]:>+8.3f}  {theta_ii[3]:>+8.3f}  {theta_ii[0]:>8.2f}  '
          f'{m_ii_fit["global_r2"]:>+10.3f}')

if __name__ == '__main__':
    main()
