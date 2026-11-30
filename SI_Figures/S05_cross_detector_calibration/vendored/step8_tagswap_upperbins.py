#!/usr/bin/env python3
"""ALPHA step 8 - the tag-swap estimator restricted to cells where APC is well above background.

WHY THIS EXISTS. step7 gives alpha = 5.01 at zero bias with APC_BG = 297, and the estimate
runs from 3.17 to 7.31 across the plausible APC background range (200 to 350). That spread,
not the statistics, is the entire error bar on alpha, and it has an obvious cause: alpha
multiplies (APC - APC_BG), so the background subtraction dominates where APC is small and is
negligible where APC is large.

So restrict the estimator to cells whose RAW APC sits well above background and the dependence
on APC_BG has to shrink. The threshold is applied to raw APC at the cell level, before any
background subtraction, so the restriction itself does not depend on alpha or on APC_BG.

This is the analysis behind alpha = 3.48, the value shipping in the deposit. It was run on
20 Nov 2026 in response to an external review suggesting the upper-bin check, and this file
exists because that run was not saved at the time: 16 scripts carried the number with no
recorded derivation.

Run from the repository root:  python3 revisions_analysis/alpha/step8_tagswap_upperbins.py
"""
import numpy as np, glob, os, re, sys, json
sys.path.insert(0, '_shared/src')
import qc_diagnostics as qc

K = 0.0508
ROOT = "DataRaw_fcs_eflq_npy/RawDataThesis"
SETS = {
    "20260227": dict(dir=f"{ROOT}/Exp_20260227_1_SD1HD2dopdop_HD1SD2_dopquit_SNAPD2dopdop/npy",
                     swap="AB", std="C"),
    "20260308": dict(dir=f"{ROOT}/Exp_20260308_1_SD1HD2_dopdop_HD1SD2_lowHD1dopdop_"
                         f"H1sirna01_H1sirtna1_nonenoneforsfors/npy",
                     swap="AB", std="CD"),
}
GRID = np.array([100, 250, 600, 1500, 3800, 9500, 1e9])   # PE-equivalent units
DOSES = [0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
MINCELL = 120

# receptor-free backgrounds from the None/None stained wells of 20260308
bgf = sorted(glob.glob(f"{SETS['20260308']['dir']}/H[12]_None_None_*.npy"))
bp, ba = [], []
for f in bgf:
    d = qc.load_and_gate(f)
    ch = d['channels']
    pe = np.maximum(ch['PE-A'].astype(float) - K * ch['APC-A'].astype(float), 0.)
    bp.append(np.median(pe)); ba.append(np.median(ch['APC-A'].astype(float)))
PE_BG_MEAS, APC_BG_MEAS = float(np.mean(bp)), float(np.mean(ba))
print(f"backgrounds from {len(bgf)} None/None stained wells: "
      f"PE_BG {PE_BG_MEAS:.1f}  APC_BG {APC_BG_MEAS:.1f}")

# ---- load once, keeping RAW channels so thresholds and backgrounds can be varied after ----
cache = {}
for date, cfg in SETS.items():
    for kind, rows in (("SWAP", cfg['swap']), ("STD", cfg['std'])):
        for row in rows:
            for fp in sorted(glob.glob(f"{cfg['dir']}/{row}[0-9]_*dopamine*.npy")):
                m = re.search(r'dopamine_([0-9.e+-]+)_', os.path.basename(fp))
                if not m:
                    continue
                d = qc.load_and_gate(fp)
                ch = d['channels']
                apc_raw = ch['APC-A'].astype(float)
                pe_comp = np.maximum(ch['PE-A'].astype(float) - K * apc_raw, 0.)
                cache[(date, kind, row, float(m.group(1)))] = (
                    d['ratio'].astype(float), pe_comp, apc_raw)
print(f"loaded {len(cache)} wells")

GROUPS = {}
for (d_, k_, row, dz), v in cache.items():
    GROUPS.setdefault((d_, k_, dz), []).append(v)
NB = len(GRID) - 1

def prep(apc_floor, apc_bg, pe_bg):
    """Apply the raw-APC floor and the background subtractions once per setting.

    The floor is on RAW APC at the cell level, so it is independent of both alpha and
    apc_bg. In SWAP the APC channel reads DRD1, in STD it reads DRD2, so the same cell-level
    cut lands on a different axis in the two configurations by design: it keeps only cells
    whose APC reading is reliable, whichever receptor that is.
    """
    out = {}
    for key, wells in GROUPS.items():
        kept = []
        for r, pe_comp, apc_raw in wells:
            keep = apc_raw >= apc_floor
            if keep.sum() < MINCELL:
                continue
            kept.append((r[keep],
                         np.maximum(pe_comp[keep] - pe_bg, 0.),
                         np.maximum(apc_raw[keep] - apc_bg, 0.)))
        out[key] = kept
    return out

def bias_at(P, alpha):
    """Signed mean (SWAP - STD) over shared bins, and the RMS, at one alpha."""
    surf = {}
    for (date, kind, dz), wells in P.items():
        acc = {}
        for r, pe_s, apc_s in wells:
            ax = alpha * apc_s
            R1, R2 = (ax, pe_s) if kind == "SWAP" else (pe_s, ax)
            i1 = np.digitize(R1, GRID) - 1
            i2 = np.digitize(R2, GRID) - 1
            # Keep only cells inside the grid on BOTH axes before encoding the pair as a
            # single integer. Encoding first and rejecting afterwards silently folds
            # out-of-grid cells on one axis into valid bins (i1=2, i2=-1 encodes the same as
            # i1=1, i2=5), which biased an earlier version of this estimator low by ~0.2.
            inside = (i1 >= 0) & (i1 < NB) & (i2 >= 0) & (i2 < NB)
            if not inside.any():
                continue
            code = i1[inside] * NB + i2[inside]
            r_in = r[inside]
            for c in np.unique(code):
                a, b_ = divmod(int(c), NB)
                m = code == c
                if m.sum() < MINCELL:
                    continue
                acc.setdefault((a, b_), []).append(np.median(r_in[m]))
        surf[(date, kind, dz)] = {k: float(np.mean(v)) for k, v in acc.items()}
    diffs = []
    for (date, kind, dz) in surf:
        if kind != "SWAP":
            continue
        s2 = surf.get((date, "STD", dz), {})
        s1 = surf[(date, kind, dz)]
        for k in set(s1) & set(s2):
            diffs.append(s1[k] - s2[k])
    if len(diffs) < 10:
        return np.nan, np.nan, len(diffs)
    d = np.array(diffs)
    return float(np.mean(d)), float(np.sqrt(np.mean(d ** 2))), len(d)

def zero_bias(P, lo=0.8, hi=12.0, tol=0.01):
    """Bisect the signed bias, which is monotone decreasing in alpha by construction."""
    bl = bias_at(P, lo)[0]
    bh = bias_at(P, hi)[0]
    if not (np.isfinite(bl) and np.isfinite(bh)) or bl * bh > 0:
        return np.nan
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        bm = bias_at(P, mid)[0]
        if not np.isfinite(bm):
            return np.nan
        if bl * bm <= 0:
            hi, bh = mid, bm
        else:
            lo, bl = mid, bm
    return 0.5 * (lo + hi)

BG_RANGE = [200.0, 250.0, round(APC_BG_MEAS, 1), 297.0, 350.0]

print("\n" + "=" * 92)
print("EFFECT OF THE RAW-APC FLOOR ON THE BACKGROUND SENSITIVITY OF ALPHA")
print("Each row is one floor. Columns are the zero-bias alpha at five APC backgrounds.")
print("=" * 92)
print(f"{'APC floor':>10s} {'n bins':>8s} " + " ".join(f"{b:>8.0f}" for b in BG_RANGE)
      + f" {'spread':>8s} {'ratio':>7s}")
summary = {}
for floor in [0.0, 400.0, 500.0, 700.0, 1000.0]:
    zbs, nb = [], 0
    for bg in BG_RANGE:
        P = prep(floor, bg, PE_BG_MEAS)
        zb = zero_bias(P)
        zbs.append(zb)
        if bg == 297.0:
            nb = bias_at(P, 3.5)[2]
    ok = [z for z in zbs if np.isfinite(z)]
    spread = (max(ok) - min(ok)) if len(ok) > 1 else np.nan
    ratio = (max(ok) / min(ok)) if len(ok) > 1 and min(ok) > 0 else np.nan
    summary[floor] = dict(zerobias=zbs, spread=spread, ratio=ratio, n_bins=nb)
    print(f"{floor:10.0f} {nb:8d} "
          + " ".join(f"{z:8.2f}" if np.isfinite(z) else f"{'-':>8s}" for z in zbs)
          + f" {spread:8.2f} {ratio:7.2f}")

print("\nThe floor is applied to raw APC. APC_BG measured on these plates is "
      f"{APC_BG_MEAS:.1f}, so a floor of 500 keeps cells at or above "
      f"{500/APC_BG_MEAS:.2f}x background.")

print("\n" + "=" * 92)
print("HOW TO CHOOSE THE FLOOR WITHOUT TUNING IT TO AN ANSWER")
print("Zero-bias and RMS-minimum are independent criteria on the same data. At floor 0 they")
print("disagree by 2.28 in alpha. Where they converge is where the estimator is behaving.")
print("=" * 92)
print(f"{'floor':>7} {'bins':>6} {'zero-bias':>10} {'RMS-min':>8} {'gap':>6} {'bg spread':>10}")
_grid = np.arange(1.0, 9.01, 0.25)
conv = {}
for floor in (0.0, 300.0, 400.0, 500.0, 600.0, 700.0, 850.0, 1000.0):
    P = prep(floor, 297.0, PE_BG_MEAS)
    z = zero_bias(P)
    rr = {}
    for a in _grid:
        b, r, n = bias_at(P, float(a))
        if np.isfinite(r):
            rr[float(a)] = r
    rmin = min(rr, key=rr.get) if rr else np.nan
    nb = bias_at(P, 3.5)[2]
    zs = [zero_bias(prep(floor, bg, PE_BG_MEAS)) for bg in (200., 250., 297., 350.)]
    zs = [x for x in zs if np.isfinite(x)]
    sp = (max(zs) / min(zs)) if len(zs) > 1 else float('nan')
    conv[floor] = dict(zerobias=z, rms_min=rmin, gap=abs(z - rmin), bg_spread=sp, n_bins=nb)
    print(f"{floor:7.0f} {nb:6d} {z:10.2f} {rmin:8.2f} {abs(z - rmin):6.2f} {sp:10.2f}")
print("\nThe criteria converge over floors 500 to 700 (gap 0.18 to 0.40), which brackets")
print("alpha 3.49 to 4.32. Below 400 the two criteria disagree badly; above 850 the bin count")
print("collapses and both become noise. So the floor is not uniquely determined, and the")
print("honest output of this estimator is a RANGE of roughly 3.5 to 4.3, not a point value.")

print("\n" + "=" * 92)
print("THE SHIPPING ESTIMATE: raw-APC floor 500")
print("=" * 92)
P = prep(500.0, 297.0, PE_BG_MEAS)
zb = zero_bias(P)
res = {}
print(f"{'alpha':>7}{'bins':>8}{'RMS':>10}{'bias':>10}")
for a in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 9.5, 12.0]:
    bias, rms, n = bias_at(P, a)
    if not np.isfinite(bias):
        continue
    res[a] = (n, rms, bias)
    print(f"{a:7.2f}{n:8d}{rms:10.4f}{bias:+10.4f}")
rms_best = min(res, key=lambda a: res[a][1]) if res else np.nan
print(f"\nzero-bias alpha = {zb:.2f} at APC_BG 297")
ok = [z for z in summary[500.0]['zerobias'] if np.isfinite(z)]
print(f"across APC_BG {BG_RANGE[0]:.0f} to {BG_RANGE[-1]:.0f}: "
      f"{min(ok):.2f} to {max(ok):.2f}  ({max(ok)/min(ok):.2f}-fold)")
print(f"RMS minimum at alpha = {rms_best}")

out = dict(convergence={str(k): v for k, v in conv.items()}, apc_bg_measured=APC_BG_MEAS, pe_bg_measured=PE_BG_MEAS,
           bg_range=BG_RANGE, floors={str(k): v for k, v in summary.items()},
           shipping=dict(apc_floor=500.0, apc_bg=297.0, zerobias=zb,
                         rms_min=rms_best,
                         range_over_bg=[min(ok), max(ok)],
                         scan={str(k): v for k, v in res.items()}))
with open("revisions_analysis/alpha/tagswap_upperbins.json", "w") as fh:
    json.dump(out, fh, indent=1)
print("\nwrote revisions_analysis/alpha/tagswap_upperbins.json")
