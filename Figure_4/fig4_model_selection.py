#!/usr/bin/env python3
"""
Fig. 4 model selection: AICc + 10-split held-out R² + isoform-vs-κ ablation.

Reuses the Fig. 4 data pipeline (generate_fig3_v3.py) verbatim: same combo
heatmap data, same locked single-receptor parameters, same qPCR AC fractions
(0.656/0.113/0.231), same model functions. Adds:
  (1) AICc (finite-sample corrected) for every model class,
  (2) 10-split held-out R² (γ / κ refit on 80%, scored on held-out 20%,
      stratified by dopamine concentration),
  (3) the isoform-vs-κ ablation (single-AC -> +isoform split -> +κ).

Run:  python3 fig4_model_selection.py
"""
import os, sys
import numpy as np
from pathlib import Path

SCRIPT_DIR = os.path.abspath(os.path.dirname(__file__))
for _p in [Path(SCRIPT_DIR).resolve(), *Path(SCRIPT_DIR).resolve().parents]:
    if (_p / ".project_root").exists():
        sys.path.insert(0, str(_p / "_shared")); break
import paths as P
import three_ac_layer as _tal

# qPCR fractions, exactly as the figure script sets them
_tal.F_AC6, _tal.F_AC7, _tal.F_AC9 = 0.656, 0.113, 0.231

FIG3 = P.fig_dir("2.5") / "data_pipeline" / "generate_fig3_v3.py"
text = FIG3.read_text()
cut = min([text.index(m) for m in ['# 9. MAIN FIGURE','# 7. MAIN FIGURE','# MAIN FIGURE'] if m in text] + [len(text)])
src = text[:cut].replace("DATA = ROOT / 'DataGated_npy'", f"DATA = Path(r'{P.DATA_GATED_DIR}')") \
                .replace("SRC  = ROOT / 'src'", f"SRC  = Path(r'{P.SRC_DIR}')")
ns = {'__name__': '__panel__', '__file__': str(FIG3)}
exec(compile(src, str(FIG3), 'exec'), ns)

# ── pull pipeline objects ──
concs = ns['concs']; hm_data = ns['hm_data']
N_APC, N_PE = ns['N_APC'], ns['N_PE']
apc_c, pea_c = ns['apc_centres'], ns['pea_centres']
f_contam = ns['f_contam']; p_gs, p_gi = ns['p_gs'], ns['p_gi']
APC_BG, ALPHA_SNAP, CONTAM = ns['APC_BG'], ns['ALPHA_SNAP'], ns['CONTAM_RESPONSE']
mb, mA, mB = ns['model_baseline'], ns['model_A_differential_eps'], ns['model_B_equal_competition']
mcoop, mkap = ns['model_cooperativity'], ns['model_C_competition']
gamma_fit, kappa_fit = ns['gamma_fit'], ns['kappa_fit']
# Model D, the zero-parameter cyclase-composition model that ships as panel D since the
# kappa model was retired (eps6 = eps_fsk/F6 makes F6*eps6 identically eps_fsk, so with
# F6+F7+F9 = 1 the cyclase fractions cancel exactly). Added here 21 Nov 2026: this script
# still scored only kappa, so the AICc and held-out R2 quoted in the Fig. 4 caption were
# the retired model's.
mdcomp = ns['model_D_composition']
from scipy.optimize import minimize_scalar

# ── flat cell list: (conc_arr, tau_gs, tau_gi, obs, fc, conc_index) ──
cells = []
for ci, conc in enumerate(concs):
    ca = np.array([conc])
    for i in range(N_APC):
        tau_gi = max((apc_c[i] - APC_BG) * ALPHA_SNAP, 0.0)
        for j in range(N_PE):
            obs = hm_data[ci][i, j]
            if np.isfinite(obs):
                cells.append((ca, pea_c[j], tau_gi, float(obs), f_contam[j], ci))
n = len(cells)
obs_all = np.array([c[3] for c in cells])

def pred(model_fn, args, idx):
    ca, tgs, tgi, obs, fc, ci = cells[idx]
    y = model_fn(ca, tgs, tgi, p_gs, p_gi, *args)[0]
    return (1.0 - fc) * y + fc * CONTAM

def resid(model_fn, args, idxs):
    return np.array([cells[k][3] - pred(model_fn, args, k) for k in idxs])

def r2_on(idxs, model_fn, args):
    o = obs_all[idxs]; sst = np.sum((o - o.mean())**2)
    sse = np.sum(resid(model_fn, args, idxs)**2)
    return 1 - sse/sst

ALL = np.arange(n)
def fit_gamma(idxs):
    f = lambda lg: np.sqrt(np.mean(resid(mcoop,(10**lg,),idxs)**2))
    g=np.linspace(-10,-3,40); lg0=g[np.argmin([f(x) for x in g])]
    return 10**minimize_scalar(f,bounds=(lg0-1,lg0+1),method='bounded').x
def fit_kappa(idxs):
    f = lambda lk: np.sqrt(np.mean(resid(mkap,(10**lk,),idxs)**2))
    g=np.linspace(-6,10,60); lk0=g[np.argmin([f(x) for x in g])]
    return 10**minimize_scalar(f,bounds=(lk0-1.5,lk0+1.5),method='bounded').x

# ── full-data fits, AIC/AICc ──
models = [
    ("Single-AC additive (Model 1)", 0, mb,    ()),
    ("Three-AC, isoform split only (diff ε)", 0, mA, ()),
    ("Three-AC + mass-action comp (equal)",   0, mB, ()),
    ("Cooperative / heterodimer γ (Model 2)", 1, mcoop, (gamma_fit,)),
    ("AC composition, 0 params [FIGURE]",     0, mdcomp, ()),
    ("AC-Integration κ (RETIRED, not in Fig)", 1, mkap,  (kappa_fit,)),
]
sst_all = np.sum((obs_all - obs_all.mean())**2)
def aic_aicc(sse, k):
    ll = -n/2*np.log(sse/n); aic = 2*k - 2*ll
    aicc = aic + (2*k*(k+1))/(n-k-1) if n-k-1>0 else aic
    return aic, aicc
rows = []
for name,k,fn,args in models:
    sse = np.sum(resid(fn,args,ALL)**2); r2 = 1-sse/sst_all
    aic,aicc = aic_aicc(sse,k)
    rows.append([name,k,r2,aic,aicc])
aicc_min = min(r[4] for r in rows)
for r in rows: r.append(r[4]-aicc_min)

# ── 10-split held-out R² (stratified by concentration) ──
rng = np.random.default_rng(0)
by_conc = {}
for idx,c in enumerate(cells): by_conc.setdefault(c[5],[]).append(idx)
heldout = {name:[] for name,_,_,_ in models}
for s in range(10):
    train, test = [], []
    for ci,idxs in by_conc.items():
        idxs=np.array(idxs); rng.shuffle(idxs); ntest=max(1,int(0.2*len(idxs)))
        test += list(idxs[:ntest]); train += list(idxs[ntest:])
    train=np.array(train); test=np.array(test)
    g=fit_gamma(train); kap=fit_kappa(train)
    fit_args={"Cooperative / heterodimer γ (Model 2)":(g,), "AC-Integration κ (RETIRED, not in Fig)":(kap,)}
    for name,k,fn,args in models:
        heldout[name].append(r2_on(test, fn, fit_args.get(name,args)))

# ── report ──
print(f"\nn = {n} combo cells (6 [DA], qPCR fractions "
      f"{ns['F_AC6']:.3f}/{ns['F_AC7']:.3f}/{ns['F_AC9']:.3f})\n")
hdr = f"{'Model':<40s}{'k':>2s}{'R²':>8s}{'AIC':>10s}{'AICc':>10s}{'ΔAICc':>9s}{'held-out R²':>13s}"
print(hdr); print('-'*len(hdr))
for name,k,r2,aic,aicc,daicc in rows:
    ho = np.median(heldout[name])
    print(f"{name:<40s}{k:>2d}{r2:>8.3f}{aic:>10.1f}{aicc:>10.1f}{daicc:>9.1f}{ho:>13.3f}")
print(f"\nγ = {gamma_fit:.3e}   κ = {kappa_fit:.4g}")
print("\nAblation (pooled R², vs single-AC additive):")
print(f"  additive                     {rows[0][2]:.3f}")
print(f"  + isoform split (diff ε)     {rows[1][2]:.3f}   (Δ {rows[1][2]-rows[0][2]:+.3f})")
print(f"  + mass-action competition    {rows[2][2]:.3f}   (Δ {rows[2][2]-rows[0][2]:+.3f})")
print(f"  + cyclase composition [FIG] {rows[4][2]:.3f}   (Δ {rows[4][2]-rows[0][2]:+.3f})")
print(f"  + κ competition (RETIRED)    {rows[5][2]:.3f}   (Δ {rows[5][2]-rows[0][2]:+.3f})")
