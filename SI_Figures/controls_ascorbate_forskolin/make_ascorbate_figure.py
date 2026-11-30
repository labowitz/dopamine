import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, glob, os, re, csv
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':0.8})
D="data"; CONCS=[0.0,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4]; MIN=300; TRUNC=0.55
ARMS={"+asc":"+200 µM ascorbate","-asc":"no ascorbate"}
COL={"+asc":"#2c6fbb","-asc":"#c0392b"}
ROW={("20260929","+asc"):"C",("20260929","-asc"):"D",("20261012","+asc"):"E",("20261012","-asc"):"F"}

def load(plate,row,conc):
    tag={0.0:'_0_'}.get(conc, f"_{conc:.0e}_".replace("e-0","e-"))
    for f in glob.glob(f"{D}/{plate}__{row}[0-9]*.npz"):
        m=re.search(r'_dopamine_([0-9e.-]+)_',f)
        if m and (float(m.group(1)) if m.group(1)!='0' else 0.0)==conc:
            z=np.load(f); return z['ratio'].astype(float), z['pe'].astype(float)
    return None,None

# plate constants
def consts(plate):
    if plate=="20261012":
        veh=[];fsk=[]
        for f in glob.glob(f"{D}/{plate}__G*.npz"):
            z=np.load(f); r=z['ratio'].astype(float)
            if 'vehicle' in f: veh.append(np.median(r))
            if 'forskolin' in f: fsk.append(np.median(r))
        return float(np.mean(veh)), float(np.mean(fsk))
    return 3.9323714027679686, 18.26284861066328     # borrowed batch constants

def ec50(c,y):
    base,top=y[0],max(y)
    if top-base<0.02: return np.nan
    half=base+0.5*(top-base)
    for i in range(1,len(y)):
        if y[i]>=half:
            x0=np.log10(c[i-1]) if c[i-1]>0 else -10.0; x1=np.log10(c[i]); y0,y1=y[i-1],y[i]
            return 10**(x1 if y1==y0 else x0+(half-y0)*(x1-x0)/(y1-y0))
    return np.nan

fig,axes=plt.subplots(1,3,figsize=(7.6,2.6))
plt.subplots_adjust(left=0.085,right=0.985,top=0.80,bottom=0.22,wspace=0.42)
rows_out=[]; ratios=[]
for ax,plate in zip(axes[:2],["20260929","20261012"]):
    b,C=consts(plate)
    pool=np.concatenate([load(plate,ROW[(plate,a)],c)[1] for a in ARMS for c in CONCS])
    pool=pool[pool>0]; edges=np.percentile(pool,[5,20,40,60,80,100])
    shades=np.linspace(0.35,1.0,len(edges)-1)
    for bi in range(len(edges)-1):
        lo,hi=edges[bi],edges[bi+1]; cur={}
        for a in ARMS:
            v=[]
            for c in CONCS:
                r,pe=load(plate,ROW[(plate,a)],c); m=(pe>=lo)&(pe<hi)
                v.append((np.median(r[m])-b)/(C-b) if m.sum()>=MIN else np.nan)
            cur[a]=np.array(v)
        if np.isnan(np.concatenate(list(cur.values()))).any(): continue
        if max(cur[a][0] for a in ARMS)>TRUNC: continue
        x=np.array([3e-10]+CONCS[1:])
        for a in ARMS:
            ax.plot(x,cur[a],'-o' if a=="+asc" else '--s',ms=3,lw=1.1,
                    color=COL[a],alpha=shades[bi],
                    label=ARMS[a] if bi==0 else None)
        e={a:ec50(CONCS,cur[a]) for a in ARMS}
        ratios.append(e["-asc"]/e["+asc"])
        rows_out.append([plate,f"{lo:.0f}-{hi:.0f}",e["+asc"]*1e9,e["-asc"]*1e9,
                         e["-asc"]/e["+asc"],max(cur["+asc"])-cur["+asc"][0],
                         max(cur["-asc"])-cur["-asc"][0]])
    ax.set_xscale('log'); ax.set_xlabel('dopamine (M)')
    ax.set_ylabel('normalised cAMP' if plate=="20260929" else '')
    ax.set_title(f"{'A' if plate=='20260929' else 'B'}   {plate}", loc='left', fontsize=9, weight='bold')
    ax.legend(frameon=False,fontsize=6.6,loc='upper left')
    for s in ('right','top'): ax.spines[s].set_visible(False)
    ax.set_ylim(-0.05,1.25)

ax=axes[2]
col=['#2c6fbb']*sum(1 for r in rows_out if r[0]=="20260929")+['#c0392b']*sum(1 for r in rows_out if r[0]=="20261012")
ax.axhline(1.0,color='k',lw=0.8,ls=':')
ax.scatter(range(len(ratios)),ratios,c=col,s=22,zorder=3)
gm=np.exp(np.mean(np.log(ratios)))
ax.axhline(gm,color='0.35',lw=1.2)
ax.annotate(f'pooled {gm:.2f}',(len(ratios)-1,gm),xytext=(0,-13),textcoords='offset points',
            ha='right',fontsize=7,color='0.3')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],marker='o',ls='',color='#2c6fbb',ms=5,label='20260929'),
                   Line2D([],[],marker='o',ls='',color='#c0392b',ms=5,label='20261012')],
          frameon=False,fontsize=6.6,loc='lower left')
ax.set_xticks(range(len(ratios))); ax.set_xticklabels([r[1].split('-')[0] for r in rows_out],rotation=45,fontsize=6)
ax.set_xlabel('PE bin lower edge'); ax.set_ylabel('EC$_{50}$ ratio\n(no ascorbate / +ascorbate)',fontsize=7.5)
ax.set_ylim(0,1.6)
ax.set_title('C   Paired EC$_{50}$ comparison', loc='left', fontsize=9, weight='bold')
for s in ('right','top'): ax.spines[s].set_visible(False)
fig.savefig("figures/ascorbate_control.png",dpi=300)

with open("results/ascorbate_per_bin.csv","w",newline="") as fh:
    w=csv.writer(fh); w.writerow(["plate","PE_bin","EC50_plus_asc_nM","EC50_no_asc_nM","EC50_ratio","amp_plus_asc","amp_no_asc"])
    w.writerows(rows_out)
print(f"bins used: {len(ratios)}   pooled EC50 ratio: {gm:.3f}")
for p in ["20260929","20261012"]:
    q=[r[4] for r in rows_out if r[0]==p]; print(f"  {p}: {np.exp(np.mean(np.log(q))):.2f} (n={len(q)})")
