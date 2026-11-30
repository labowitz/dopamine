#!/usr/bin/env python3
"""ALPHA step 9 - amplitude-potency superposition, every session over a COMMON expression range.

WHY THIS EXISTS. step6 fits each session with its own fixed bin edges, so each session's
estimate is taken over whatever expression range that session happened to populate. Its
per-session free alphas scatter 1.33 to 7.13. Because the SNAP-to-HALO relationship is not
exactly constant across expression (see the Q-Q analysis), that scatter confounds two things:
genuine session-to-session variability, and sessions sampling different parts of a curved
relationship.

Jan's proposal, implemented here: use ONE estimator on ALL sessions, restricted to the SAME
converted expression window, so the comparison is like for like.

THE ESTIMATOR, which is model-free.
  Within each tag, bin cells by their own surface label and take the per-bin dose-response.
  Potency shifts systematically with receptor abundance, so each tag gives a curve of
  log10(EC50) against log10(abundance). The same receptor at the same true abundance must have
  the same potency whichever dye reports it, so the correct conversion is the horizontal shift
  that superimposes the SNAP curve onto the HALO curve. EC50 is read off by interpolation of
  the half-maximal crossing, with no operational model and no fitted receptor parameters.

Run from the repository root.
"""
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, '_shared/src')
import qc_diagnostics as qc  # noqa: E402

K = 0.0508           # PE <- PE - K*APC bleedthrough
PE_BG, APC_BG = 194.1, 297.0
DOSES = np.array([0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4])
MINCELL = 150

SESS = {
    "20260928":  ("revisions_data/Exp_20260928_1_HD1_SD1_SD1_HD1_dopamine_8pbs/npy", "AD", "BC"),
    "20261007a": ("revisions_data/Exp_20261007_1_HD1_SD1_mD1-25_mD1-100_HD1-25_HD1-100-rep1/npy", "A", "B"),
    "20261007b": ("revisions_data/Exp_20261007_1_HD1_SD1_mD1-25_mD1-100_HD1-25_HD1-100-rep2/npy", "A", "B"),
    "20261013":  ("revisions_data/Exp_20261013_1_3xHD1_3xSD1/npy", "ABC", "DEF"),
}

# quarter-decade bins on each detector's own axis, background subtracted
EDGES_PE = 10 ** np.arange(np.log10(80), np.log10(3e4) + 1e-9, 0.25)
EDGES_APC = 10 ** np.arange(np.log10(20), np.log10(1e4) + 1e-9, 0.25)

def load(fp):
    d = qc.load_and_gate(fp)
    ch = d['channels']
    pe = np.maximum(ch['PE-A'].astype(float) - K * ch['APC-A'].astype(float), 0.)
    return (d['ratio'],
            np.maximum(pe - PE_BG, 0.),
            np.maximum(ch['APC-A'].astype(float) - APC_BG, 0.))

def ec50(resp):
    """Half-maximal crossing of a 7-point dose-response, by log-linear interpolation.
    Returns log10(EC50 in M), or nan if the curve does not rise cleanly."""
    y = np.asarray(resp, float)
    if not np.all(np.isfinite(y)):
        return np.nan
    y0, ymax = y[0], y.max()
    if ymax - y0 < 0.15 * max(abs(y0), 1e-9):      # needs a real response
        return np.nan
    half = y0 + 0.5 * (ymax - y0)
    for i in range(1, len(y)):
        if y[i] >= half:
            if i == 1:                              # crosses below the lowest non-zero dose
                return np.nan
            x1, x2 = np.log10(DOSES[i - 1]), np.log10(DOSES[i])
            y1, y2 = y[i - 1], y[i]
            if y2 == y1:
                return np.nan
            return x1 + (half - y1) * (x2 - x1) / (y2 - y1)
    return np.nan

def curve(folder, rows, tag, edges):
    """Return (abundance, log10 EC50) per bin for one tag in one session."""
    files = sorted(glob.glob(folder + "/*.npy"))
    want = f"_{tag}-DRD1_"
    per_bin = {}
    for row in rows:
        fs = sorted([f for f in files
                     if re.match(rf'{row}\d', os.path.basename(f)) and want in os.path.basename(f)],
                    key=lambda f: int(re.match(r'[A-H](\d+)', os.path.basename(f)).group(1)))
        if len(fs) != 7:
            continue
        cols = []
        for fp in fs:
            r, p, a = load(fp)
            sig = p if tag == "HALO" else a
            cols.append((r, sig))
        for bi in range(len(edges) - 1):
            lo, hi = edges[bi], edges[bi + 1]
            resp, cen, ok = [], [], True
            for r, sig in cols:
                m = (sig >= lo) & (sig < hi)
                if m.sum() < MINCELL:
                    ok = False
                    break
                resp.append(np.median(r[m]))
                cen.append(np.median(sig[m]))
            if not ok:
                continue
            e = ec50(resp)
            if np.isfinite(e):
                per_bin.setdefault(bi, []).append((np.median(cen), e))
    out = [(np.mean([v[0] for v in vs]), np.mean([v[1] for v in vs])) for vs in per_bin.values()]
    return np.array(sorted(out)) if out else np.empty((0, 2))

def fit_s(halo, snap, window):
    """Horizontal shift that superimposes SNAP onto HALO, both restricted to `window`
    (in PE-equivalent units). Returns (s, rms, n_snap_used)."""
    if len(halo) < 3 or len(snap) < 2:
        return np.nan, np.nan, 0
    lo, hi = window
    h = halo[(halo[:, 0] >= lo) & (halo[:, 0] <= hi)]
    if len(h) < 3:
        return np.nan, np.nan, 0
    lx, ly = np.log10(h[:, 0]), h[:, 1]

    def cost(s):
        x = snap[:, 0] * s
        m = (x >= lo) & (x <= hi)
        if m.sum() < 2:
            return np.inf, 0
        pred = np.interp(np.log10(x[m]), lx, ly, left=np.nan, right=np.nan)
        d = snap[m, 1] - pred
        d = d[np.isfinite(d)]
        if len(d) < 2:
            return np.inf, 0
        return float(np.sqrt(np.mean(d ** 2))), len(d)

    grid = 10 ** np.linspace(np.log10(0.3), np.log10(40), 600)
    vals = [cost(s) for s in grid]
    rms = np.array([v[0] for v in vals])
    if not np.isfinite(rms).any():
        return np.nan, np.nan, 0
    j = int(np.nanargmin(rms))
    return float(grid[j]), float(rms[j]), vals[j][1]

def main():
    print("Amplitude-potency superposition, one estimator, common expression window.\n")
    curves = {}
    for s, (folder, rh, rs) in SESS.items():
        curves[s] = (curve(folder, rh, "HALO", EDGES_PE),
                     curve(folder, rs, "SNAP", EDGES_APC))
        h, sn = curves[s]
        print(f"  {s:<11} HALO bins {len(h):>2}  SNAP bins {len(sn):>2}", end="")
        if len(h):
            print(f"   HALO PE range {h[0,0]:>7.0f} to {h[-1,0]:>7.0f}", end="")
        print()

    for window in ((300., 3000.), (200., 5000.), (500., 2000.)):
        print(f"\n=== common window, PE-equivalent {window[0]:.0f} to {window[1]:.0f} ===")
        print(f"  {'session':<12}{'s':>8}{'rms(logEC50)':>14}{'n bins':>8}")
        vals = []
        for s in SESS:
            h, sn = curves[s]
            v, rms, n = fit_s(h, sn, window)
            vals.append(v)
            print(f"  {s:<12}{v:>8.2f}{rms:>14.3f}{n:>8}" if np.isfinite(v)
                  else f"  {s:<12}{'n/a':>8}{'':>14}{n:>8}")
        v = np.array([x for x in vals if np.isfinite(x)])
        if len(v) > 1:
            print(f"  {'':<12}{'':>8}  geometric mean {float(np.exp(np.mean(np.log(v)))):.2f}"
                  f"   spread {v.min():.2f} to {v.max():.2f}  ({v.max()/v.min():.1f}-fold)")

if __name__ == "__main__":
    main()
