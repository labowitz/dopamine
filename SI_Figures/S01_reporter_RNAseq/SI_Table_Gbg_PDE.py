"""
Supplementary table: G-beta, G-gamma and phosphodiesterase expression in the
CHO-K1::cAMPinG1 reporter line.

Supports two claims:
         manipulation is needed
         expressed, so IBMX suppresses the whole cAMP-hydrolyzing complement

Same conventions as the rebuilt SI Figure 1:
  CPM    mean over all seven baseline libraries (control + non-targeting), so the
         CPM column and the read column describe the same libraries. SI Fig. 1 bars
         use the three untreated controls only; this table contains no gene that
         appears in that figure, so the two cannot disagree.
  reads  summed raw counts over the same seven libraries
  call   detected if >=1 read in >=5 of 7 baseline libraries
"""
import csv, statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
CTRL = {'b1': ["8BNYLM_1", "8BNYLM_8"],                       'b2': ["5XSKSK_1"]}
BASE = {'b1': ["8BNYLM_1", "8BNYLM_8", "8BNYLM_2", "8BNYLM_14"],
        'b2': ["5XSKSK_1", "5XSKSK_2", "5XSKSK_3"]}
FILES = {'b1': DATA / "8BNYLM-expression-matrix.tsv",
         'b2': DATA / "5XSKSK-expression-matrix.tsv"}
MIN_LIBS = 5

D = {}
for b, f in FILES.items():
    R = list(csv.reader(open(f), delimiter='\t')); h = R[0]
    D[b] = ({x[1].upper(): x for x in R[1:]},
            {k[:-4]: i for i, k in enumerate(h) if k.endswith('_cpm')},
            {k[:-6]: i for i, k in enumerate(h) if k.endswith('_count')})

def stat(gene):
    cpm, cnt = [], []
    for b in FILES:
        g, ci, ni = D[b]
        if gene not in g:
            return None
        r = g[gene]
        cpm += [float(r[ci[c]]) for c in BASE[b]]
        cnt += [float(r[ni[c]]) for c in BASE[b]]
    nd = sum(1 for c in cnt if c >= 1)
    return st.mean(cpm), min(cpm), max(cpm), int(sum(cnt)), nd, nd >= MIN_LIBS

# gene, group, note
ROWS = [
    ("GNB1", "G protein beta", ""), ("GNB2", "G protein beta", ""),
    ("GNB3", "G protein beta", ""), ("GNB4", "G protein beta", ""),
    ("GNB5", "G protein beta", ""),
    ("GNG12", "G protein gamma", ""), ("GNG11", "G protein gamma", ""),
    ("GNG5",  "G protein gamma", ""), ("GNG10", "G protein gamma", ""),
    ("GNG8",  "G protein gamma", ""), ("GNG3",  "G protein gamma", ""),
    ("GNG2",  "G protein gamma", ""), ("GNG4",  "G protein gamma", ""),
    ("GNG7",  "G protein gamma", ""), ("GNG13", "G protein gamma", ""),
    ("GNGT1", "G protein gamma", "retina/transducin"),
    ("GNGT2", "G protein gamma", "retina/transducin"),
    ("PDE4A",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE4B",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE7A",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE10A", "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE4D",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE1A",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE1B",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE1C",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE2A",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE3A",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE3B",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE4C",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE7B",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE11A", "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-sensitive"),
    ("PDE8A",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-INSENSITIVE"),
    ("PDE8B",  "Phosphodiesterase, cAMP-hydrolyzing", "IBMX-INSENSITIVE"),
    ("PDE5A", "Phosphodiesterase, cGMP-specific", "does not hydrolyze cAMP"),
    ("PDE6A", "Phosphodiesterase, cGMP-specific", "does not hydrolyze cAMP"),
    ("PDE6B", "Phosphodiesterase, cGMP-specific", "does not hydrolyze cAMP"),
    ("PDE6C", "Phosphodiesterase, cGMP-specific", "does not hydrolyze cAMP"),
    ("PDE9A", "Phosphodiesterase, cGMP-specific", "IBMX-insensitive; cGMP only"),
]

out = [["Gene", "Group", "Note", "CPM (7 libraries, mean)", "CPM range",
        "Reads (7 libraries)", "Libraries detected", "Call"]]
md = ["| Gene | Group | Note | CPM | range | reads | libs | call |",
      "|---|---|---|---|---|---|---|---|"]
summary = {}
for gene, grp, note in ROWS:
    s = stat(gene)
    if s is None:
        out.append([gene, grp, note, "n/a", "n/a", "n/a", "n/a", "absent from annotation"])
        md.append(f"| {gene} | {grp} | {note} | n/a | n/a | n/a | n/a | absent |")
        continue
    m, lo, hi, reads, nd, det = s
    call = "detected" if det else "below detection"
    summary.setdefault(grp, [0, 0])
    summary[grp][1] += 1
    if det: summary[grp][0] += 1
    out.append([gene, grp, note, f"{m:.2f}", f"{lo:.2f}-{hi:.2f}", reads, f"{nd}/7", call])
    md.append(f"| {gene} | {grp} | {note} | {m:.2f} | {lo:.2f}–{hi:.2f} | {reads} | {nd}/7 | {call} |")

with open(HERE / "SI_Table_Gbg_PDE.csv", "w", newline="") as fh:
    csv.writer(fh).writerows(out)
open(HERE / "SI_Table_Gbg_PDE.md", "w").write("\n".join(md) + "\n")

print("\n".join(md))
print("\nDETECTED / TOTAL by group:")
for g, (d, t) in summary.items():
    print(f"  {g:38} {d}/{t}")
print("\nwrote SI_Table_Gbg_PDE.csv and .md")
