#!/usr/bin/env python3
"""

Pulls only the columns the analysis uses (Cit/KO ratio, APC-corrected PE, FSC-A),
subsamples to 25,000 cells per well (seed 0), writes float32 .npz into data/.

Source wells
------------
untransfected triplets   Exp_20261011 G1-G6, Exp_20261012 G1-G6, Exp_20261013 C1-C6
                         (vehicle / 100 uM dopamine / 10 uM forskolin, two reps per date)
untransfected partial    Exp_20261007 E1-E4  (dopamine 1e-7..1e-4, no vehicle, single rep)
untransfected fsk/PBS    Exp_20261001 F1-F4  (forskolin and PBS only, two reps)
antagonist               Exp_20261013 D/E/F rows, HALO-DRD1 + SCH-23390 1 uM / 100 nM / 10 nM
matched control          Exp_20261013_1_3xHD1_3xSD1 rows A/B/C, HALO-DRD1, no antagonist
published batch          DataGated_npy/HALO-DRD1__dopamine__baseline, 42 wells over six dates,
                         the Figure 3A data. Used for the fine low-PE titration, where six
                         independent dates are needed to show the small response is reproducible.

Run from this folder:  python3 -I extract_data.py

"""
import os, re, sys, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "_shared", "src"))
import qc_diagnostics as qc

RAW = os.path.join(ROOT, "revisions_data")
OUT = os.path.join(HERE, "data")
NSUB = 25_000
SEED = 0
K_APC = 0.0508          # APC-A spillover into PE-A, same coefficient used elsewhere


def grab(path, tag, **meta):
    d = qc.load_and_gate(path)
    ch = d["channels"]
    pe = ch["PE-A"].astype(np.float64)
    apc = ch["APC-A"].astype(np.float64) if "APC-A" in ch else np.zeros_like(pe)
    pe = np.maximum(pe - K_APC * apc, 0.0)
    r = d["ratio"].astype(np.float64)
    fsc = ch["FSC-A"].astype(np.float64)
    n = len(r)
    if n > NSUB:
        idx = np.random.default_rng(SEED).choice(n, NSUB, replace=False)
        r, pe, fsc = r[idx], pe[idx], fsc[idx]
    np.savez_compressed(
        os.path.join(OUT, tag + ".npz"),
        ratio=r.astype(np.float32), pe=pe.astype(np.float32), fsc=fsc.astype(np.float32),
        n_total=n, **meta)
    return n


def conc_from(name):
    m = re.search(r"_dopamine_([0-9eE.+-]+)_", name)
    return 0.0 if (m is None or m.group(1) == "0") else float(m.group(1))


jobs = []

# --- untransfected triplets, three dates x two replicates -------------------
TRIPLETS = [
    ("Exp_20261011_1_3xSD2_3xHD2_2xpbs-dopa-fors", "20261011", "G", 1),
    ("Exp_20261012_1_HD2fors-5_3xHD2fors-6_HD1vit_HD1novitC", "20261012", "G", 1),
    ("Exp_20261013_1_HD2fors3_2xpbsdopfors-5_D054threecurves", "20261013", "C", 1),
]
for folder, date, row, _ in TRIPLETS:
    for col, treat in [(1, "vehicle"), (2, "dopamine_1e-4"), (3, "forskolin_1e-5"),
                       (4, "vehicle"), (5, "dopamine_1e-4"), (6, "forskolin_1e-5")]:
        rep = 1 if col <= 3 else 2
        hits = glob.glob(os.path.join(RAW, folder, "npy", f"{row}{col}_None_*.npy"))
        assert len(hits) == 1, (folder, row, col, hits)
        jobs.append((hits[0], f"untx__{date}__rep{rep}__{treat}",
                     dict(group="untransfected", date=date, rep=rep, treat=treat)))

# --- untransfected partial dopamine series, no vehicle ----------------------
for col, dose in [(1, 1e-7), (2, 1e-6), (3, 1e-5), (4, 1e-4)]:
    hits = glob.glob(os.path.join(
        RAW, "Exp_20261007_1_HD1_vitC_novitC_vitc_noVitc", "npy", f"E{col}_None_*.npy"))
    assert len(hits) == 1, (col, hits)
    jobs.append((hits[0], f"untxseries__20261007__{dose:g}",
                 dict(group="untransfected_series", date="20261007", dose=dose)))

# --- untransfected forskolin / PBS, a fourth date ---------------------------
for col, treat in [(1, "forskolin_1e-5"), (2, "vehicle"),
                   (3, "forskolin_1e-5"), (4, "vehicle")]:
    rep = 1 if col <= 2 else 2
    hits = glob.glob(os.path.join(
        RAW, "Exp_20261001_1_mycD2-50_HALOD2-50_mycD2-150_HALOD2-150_HD2-mix_untransfected",
        "npy", f"F{col}_None_*.npy"))
    assert len(hits) == 1, (col, hits)
    jobs.append((hits[0], f"untxfsk__20261001__rep{rep}__{treat}",
                 dict(group="untransfected_fsk_only", date="20261001", rep=rep, treat=treat)))

# --- antagonist rows --------------------------------------------------------
ANT = "Exp_20261013_1_HD2fors3_2xpbsdopfors-5_D054threecurves"
for row, label in [("D", "SCH_1e-6"), ("E", "SCH_1e-7"), ("F", "SCH_1e-8")]:
    for p in sorted(glob.glob(os.path.join(RAW, ANT, "npy", f"{row}[1-7]_HALO-DRD1_*.npy"))):
        c = conc_from(os.path.basename(p))
        jobs.append((p, f"ant__{label}__{c:g}",
                     dict(group="antagonist", arm=label, dose=c, date="20261013")))

# --- matched no-antagonist control, same date -------------------------------
CTL = "Exp_20261013_1_3xHD1_3xSD1"
for row, rep in [("A", 1), ("B", 2), ("C", 3)]:
    for p in sorted(glob.glob(os.path.join(RAW, CTL, "npy", f"{row}[1-7]_HALO-DRD1_*.npy"))):
        c = conc_from(os.path.basename(p))
        jobs.append((p, f"ant__SCH_0__rep{rep}__{c:g}",
                     dict(group="antagonist", arm="SCH_0", rep=rep, dose=c, date="20261013")))

# --- published batch, six dates, the Figure 3A titration ------------------
PUB = os.path.join(ROOT, "DataGated_npy", "HALO-DRD1__dopamine__baseline")
for p in sorted(glob.glob(os.path.join(PUB, "*_HALO-DRD1_*.npy"))):
    b = os.path.basename(p)
    date = b.rsplit("_", 1)[-1][:-4]
    c = conc_from(b)
    jobs.append((p, f"pub__{date}__{c:g}",
                 dict(group="published", date=date, dose=c)))

if __name__ == "__main__":
    tot = 0
    for path, tag, meta in jobs:
        n = grab(path, tag, **meta)
        tot += 1
        print(f"{tag:42s}  n={n:>8,}  <- {os.path.basename(path)}")
    size = sum(os.path.getsize(os.path.join(OUT, f)) for f in os.listdir(OUT))
    print(f"\n{tot} wells written, {size/1e6:.1f} MB in data/")
