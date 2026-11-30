#!/usr/bin/env python3
"""The small dopamine response of apparently unlabelled cells, and its DRD1 dependence.

Cells at the bottom of the PE-A axis in Figure 2B still show a small dopamine response.
This script resolves that band finely, then tests the response two ways: against PE-matched
genuinely untransfected cells, and against a selective DRD1 antagonist.

Writes results/*.csv. Run after extract_data.py:  python3 -I analyze.py
"""
import os, glob, csv, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
R = os.path.join(HERE, "results")

# Fine bins across the low-PE-A band. The last bin is a clearly labelled
# population, carried along as a reference.
FINE = [(0, 50), (50, 100), (100, 200), (200, 350), (350, 550), (550, 762), (762, 2718)]
DOSES = [0.0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
MIN_CELLS = 200
UNTX_DATES = ["20261011", "20261012", "20261013"]   # 20261001 excluded, see README


def Z(tag):
    return np.load(os.path.join(D, tag + ".npz"), allow_pickle=True)


def med(z, lo, hi):
    pe = z["pe"].astype(float)
    m = (pe >= lo) & (pe < hi)
    return (float(np.median(z["ratio"][m])), int(m.sum())) if m.sum() >= MIN_CELLS \
        else (np.nan, int(m.sum()))


def write(name, header, rows):
    with open(os.path.join(R, name), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(header); w.writerows(rows)
    print(f"  -> results/{name}")


def bar(label, vals, fold=None, n=None):
    s = f"   {label:>13}  " + "  ".join(f"{v:6.2f}" if v == v else "    --" for v in vals)
    if fold is not None:
        s += f"   fold {fold:5.2f}"
    if n is not None:
        s += f"   min n {n:>7,}"
    print(s)


# =========================================================== 1. the PE axis itself
print("\n1. WHERE THE 'UNTRANSFECTED-LOOKING' CELLS SIT ON THE PE-A AXIS")
untx_pe = np.concatenate([Z(f"untx__{d}__rep{r}__vehicle")["pe"] for d in UNTX_DATES
                          for r in (1, 2)]).astype(float)
print(f"   genuinely untransfected cells, n = {len(untx_pe):,}")
for p in [50, 75, 90, 95, 99]:
    print(f"     p{p:<3d} PE-A = {np.percentile(untx_pe, p):8.1f}")
print(f"     fraction above 762 = {np.mean(untx_pe > 762):.4f}")
print("   So the autofluorescence background of a cell with no receptor at all already")
print("   reaches PE-A of a few hundred. Everything below ~762 reads as 'unlabelled' by eye,")
print("   which is the band the comment is about.")
rows = [[p, f"{np.percentile(untx_pe, p):.1f}"] for p in [10, 25, 50, 75, 90, 95, 99, 99.9]]
write("untransfected_PE_distribution.csv", ["percentile", "PE_A"], rows)

# =========================================================== 2. fine titration
print("\n2. FINE LOW-PE TITRATION, published batch, six independent dates")
pub = collections.defaultdict(dict)
for f in glob.glob(os.path.join(D, "pub__*.npz")):
    _, date, dose = os.path.basename(f)[:-4].split("__")
    pub[date][float(dose)] = f
dates = sorted(pub)
print(f"   dates: {', '.join(dates)}")
print(f"   {'PE-A bin':>13}  " + "  ".join(f"{c:>6.0e}" if c else f"{'veh':>6}" for c in DOSES))

fine_rows, fine_curves = [], {}
for lo, hi in FINE:
    per_date, ns = [], []
    for dt in dates:
        v = []
        for c in DOSES:
            m, n = med(np.load(pub[dt][c], allow_pickle=True), lo, hi)
            v.append(m); ns.append(n)
        per_date.append(v)
    A = np.array(per_date)
    mu = np.nanmean(A, axis=0)
    fine_curves[(lo, hi)] = A
    bar(f"{lo:,}-{hi:,}", mu, fold=mu[-1] / mu[0], n=min(ns))
    folds = A[:, -1] / A[:, 0]
    for i, dt in enumerate(dates):
        fine_rows.append([f"{lo}-{hi}", dt, *[f"{x:.4f}" for x in A[i]], f"{folds[i]:.4f}"])
    print(f"   {'':13}  per-date fold: " +
          "  ".join(f"{f:.2f}" for f in folds) +
          f"   (mean {folds.mean():.2f}, range {folds.min():.2f}-{folds.max():.2f})")
write("fine_bins_published_batch.csv",
      ["PE_bin", "date"] + [f"DA_{c:g}" for c in DOSES] + ["fold_100uM_over_vehicle"], fine_rows)

print("\n   The response does not switch on at a threshold. It declines smoothly into the")
print("   unlabelled band and is still present, small but dose-dependent, in the lowest bin.")

# =========================================================== 3. PE-matched untransfected
print("\n3. PE-MATCHED CONTROL: do genuinely untransfected cells respond in the same bins?")
print(f"   {'PE-A bin':>13}  {'veh':>7} {'DA 100uM':>9} {'fold':>6}  |  {'FSK 10uM':>9} {'fold':>6}   min n")
mrows = []
for lo, hi in FINE:
    acc = {}
    for tag, key in [("veh", "vehicle"), ("DA", "dopamine_1e-4"), ("FSK", "forskolin_1e-5")]:
        vals = []
        for dt in UNTX_DATES:
            for r in (1, 2):
                m, n = med(Z(f"untx__{dt}__rep{r}__{key}"), lo, hi)
                if m == m:
                    vals.append(m)
        acc[tag] = np.array(vals)
    nmin = min(med(Z(f"untx__{dt}__rep{r}__vehicle"), lo, hi)[1]
               for dt in UNTX_DATES for r in (1, 2))
    fda = acc["DA"].mean() / acc["veh"].mean()
    ffk = acc["FSK"].mean() / acc["veh"].mean()
    print(f"   {lo:>6,}-{hi:<6,}  {acc['veh'].mean():7.2f} {acc['DA'].mean():9.2f} {fda:6.3f}"
          f"  |  {acc['FSK'].mean():9.2f} {ffk:6.2f}   {nmin:,}")
    for i in range(len(acc["veh"])):
        mrows.append([f"{lo}-{hi}", i + 1, f"{acc['veh'][i]:.4f}", f"{acc['DA'][i]:.4f}",
                      f"{acc['FSK'][i]:.4f}", f"{acc['DA'][i]/acc['veh'][i]:.4f}",
                      f"{acc['FSK'][i]/acc['veh'][i]:.4f}"])
write("untransfected_PE_matched.csv",
      ["PE_bin", "replicate", "vehicle", "DA_100uM", "FSK_10uM", "DA_fold", "FSK_fold"], mrows)

print("\n   Flat at 1.01 in every bin, including the bins where transfected cells respond.")
print("   Forskolin raises the same cells 4.6-fold, so the sensor and the cyclase both work.")
print("   The small response is therefore not autofluorescence, not a gating artifact, and not")
print("   a property of cells that happen to sit at low PE-A. It needs the transfection.")

# =========================================================== 4. antagonist
print("\n4. SELECTIVE DRD1 ANTAGONIST IN THE SAME FINE BINS, Exp_20261013")
ARMS = [("none", None), ("10 nM", "SCH_1e-8"), ("100 nM", "SCH_1e-7"), ("1 uM", "SCH_1e-6")]
arows = []
for lo, hi in FINE:
    print(f"\n   PE-A {lo:,}-{hi:,}")
    for label, key in ARMS:
        if key is None:
            v, ns = [], []
            for c in DOSES:
                mm = [med(Z(f"ant__SCH_0__rep{r}__{c:g}"), lo, hi) for r in (1, 2, 3)]
                v.append(np.nanmean([x[0] for x in mm])); ns.append(sum(x[1] for x in mm))
        else:
            out = [med(Z(f"ant__{key}__{c:g}"), lo, hi) for c in DOSES]
            v = [x[0] for x in out]; ns = [x[1] for x in out]
        bar(label, v, fold=v[-1] / v[0], n=min(ns))
        for c, x, n in zip(DOSES, v, ns):
            arows.append([f"{lo}-{hi}", label, f"{c:g}", "" if x != x else f"{x:.4f}", n])
write("antagonist_fine_bins.csv",
      ["PE_bin", "antagonist", "dopamine_M", "median_ratio", "n_cells"], arows)

lo, hi = 0, 200
f0 = np.nanmean([med(Z(f"ant__SCH_0__rep{r}__0.0001"), lo, hi)[0] /
                 med(Z(f"ant__SCH_0__rep{r}__0"), lo, hi)[0] for r in (1, 2, 3)])
f1 = med(Z("ant__SCH_1e-6__0.0001"), lo, hi)[0] / med(Z("ant__SCH_1e-6__0"), lo, hi)[0]
print(f"\n   The block follows the response all the way down. Pooling PE-A {lo}-{hi}, the")
print(f"   apparently unlabelled band, the response is {f0:.2f}-fold without antagonist and")
print(f"   {f1:.2f}-fold at 1 uM SCH-23390. The small signal the comment points at is the same")
print("   receptor-mediated signal as the large one, scaled down.")
print("\nNote: arms sit on different plates and do not share a vehicle level, so fold-change")
print("over each arm's own vehicle is the comparable quantity, not the absolute ratio.")
