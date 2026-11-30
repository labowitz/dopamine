#!/usr/bin/env python3
"""Single pooled panel: dopamine dose-response +/- 200 uM ascorbate,
curves coloured by surface DRD1 density, averaged over the two replicates."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, glob, re, csv
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':0.8})

D="data"; CONCS=[0.0,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4]; MIN=300; TRUNC=0.55
PLATES=["20260929","20261012"]
ROW={("20260929","+asc"):"C",("20260929","-asc"):"D",("20261012","+asc"):"E",("20261012","-asc"):"F"}

def load(plate,row,conc):
    for f in glob.glob(f"{D}/{plate}__{row}[0-9]*.npz"):
        m=re.search(r'_dopamine_([0-9e.-]+)_',f)
        if m and (float(m.group(1)) if m.group(1)!='0' else 0.0)==conc:
            z=np.load(f); return z['ratio'].astype(float), z['pe'].astype(float)
    raise FileNotFoundError(plate,row,conc)

def consts(plate):
    if plate=="20261012":
        veh=[np.median(np.load(f)['ratio']) for f in glob.glob(f"{D}/{plate}__G*.npz") if 'vehicle'   in f]
        fsk=[np.median(np.load(f)['ratio']) for f in glob.glob(f"{D}/{plate}__G*.npz") if 'forskolin' in f]
        return float(np.mean(veh)), float(np.mean(fsk))
    return 3.9323714027679686, 18.26284861066328

# common absolute PE bins across BOTH replicates
pool=np.concatenate([load(p,ROW[(p,a)],c)[1] for p in PLATES for a in ("+asc","-asc") for c in CONCS])
pool=pool[pool>0]
EDGES=np.percentile(pool,[10,30,50,70,90,99])

curves={}      # (bin, arm) -> array (n_plates, n_concs)
for bi in range(len(EDGES)-1):
    lo,hi=EDGES[bi],EDGES[bi+1]
    for arm in ("+asc","-asc"):
        stack=[]
        for p in PLATES:
            b,C=consts(p); v=[]
            for c in CONCS:
                r,pe=load(p,ROW[(p,arm)],c); m=(pe>=lo)&(pe<hi)
                v.append((np.median(r[m])-b)/(C-b) if m.sum()>=MIN else np.nan)
            stack.append(v)
        curves[(bi,arm)]=np.array(stack)

keep=[bi for bi in range(len(EDGES)-1)
      if not np.isnan(np.concatenate([curves[(bi,a)] for a in ("+asc","-asc")])).any()
      and max(np.nanmean(curves[(bi,a)],axis=0)[0] for a in ("+asc","-asc"))<=TRUNC]

fig,ax=plt.subplots(figsize=(4.9,3.1))
plt.subplots_adjust(left=0.155,right=0.655,top=0.89,bottom=0.17)
cmap=plt.cm.viridis(np.linspace(0.08,0.88,len(keep)))
x=np.array([3e-10]+CONCS[1:])
rows=[]
for k,bi in enumerate(keep):
    for arm,ls,mk,fill in (("+asc","-","o",True),("-asc","--","s",False)):
        m=np.nanmean(curves[(bi,arm)],axis=0); sd=np.nanstd(curves[(bi,arm)],axis=0)
        ax.errorbar(x,m,yerr=sd,ls=ls,marker=mk,ms=3.4,lw=1.2,capsize=1.8,
                    color=cmap[k], mfc=cmap[k] if fill else 'white', mew=1.0,
                    label=f"{EDGES[bi]:.0f}–{EDGES[bi+1]:.0f}" if arm=="+asc" else None)
        rows.append([f"{EDGES[bi]:.0f}-{EDGES[bi+1]:.0f}", arm]+[f"{a:.4f}" for a in m]+[f"{a:.4f}" for a in sd])
ax.set_xscale('log'); ax.set_xlabel('dopamine (M)')
ax.set_ylabel('normalised cAMP\n(0 = reporter floor, 1 = FSK ceiling)', fontsize=7.5)
ax.set_ylim(-0.05,1.25)
for s in ('right','top'): ax.spines[s].set_visible(False)
leg1=ax.legend(title='surface DRD1\n(PE-A, a.u.)', frameon=False, fontsize=6.4, title_fontsize=6.6,
               loc='upper left', bbox_to_anchor=(1.01,1.02), handlelength=1.4)
from matplotlib.lines import Line2D
ax.add_artist(leg1)
ax.legend(handles=[Line2D([],[],ls='-', marker='o',color='0.25',ms=4,label='+200 µM ascorbate'),
                   Line2D([],[],ls='--',marker='s',color='0.25',ms=4,mfc='white',label='no ascorbate')],
          frameon=False, fontsize=6.4, loc='upper left', bbox_to_anchor=(1.01,0.40), handlelength=1.8)
ax.set_title('Dopamine dose-response \u00b1 ascorbate\nmean of 2 replicates, error bars = SD', fontsize=8, weight='bold', loc='left')
fig.savefig("figures/ascorbate_pooled.png", dpi=300)

with open("results/ascorbate_pooled_curves.csv","w",newline="") as fh:
    w=csv.writer(fh)
    w.writerow(["PE_bin","arm"]+[f"mean_{c:.0e}" for c in CONCS]+[f"sd_{c:.0e}" for c in CONCS])
    w.writerows(rows)
print(f"bins plotted: {len(keep)} of {len(EDGES)-1}   edges: {np.round(EDGES,0)}")
print("mean |+asc - -asc| across all bins/concs: "
      f"{np.nanmean([abs(np.nanmean(curves[(bi,'+asc')],axis=0)-np.nanmean(curves[(bi,'-asc')],axis=0)) for bi in keep]):.4f}")
