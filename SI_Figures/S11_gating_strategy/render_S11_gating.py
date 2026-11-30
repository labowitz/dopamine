#!/usr/bin/env python3
"""Supplementary Figure S11 — representative flow cytometry gating strategy.

Sequential gating of one representative combinatorial (HALO-DRD1 + SNAP-DRD2)
raw .fcs file: (1) FSC-A x SSC-A cells gate (diagonal covariance ellipse,
2.5 sigma), (2) reporter-expressing gate on KO525 (main KO525+ peak; the exact
gate is the central 99% of the parental CHO-K1::cAMPinG1 KO525 distribution,
see Methods), (3) surface-receptor gating on HALO-DRD1 (PE-A) and SNAP-DRD2
(APC-A). Requires flowio, numpy, matplotlib. Raw .fcs is in the fcs data bundle.
"""
import os, sys
from pathlib import Path
import numpy as np, flowio
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

HERE = Path(__file__).resolve().parent
ROOT = next((p for p in [HERE,*HERE.parents] if (p/'.project_root').exists()), HERE.parents[2])
FCS = ROOT/'DataRaw_fcs_eflq_npy'/'RawDataThesis'/ \
      'Exp_20260409_1_HD1SD2_AC9_AC67_WT_dopamine'/ \
      'B3_HALO-DRD1_SNAP-DRD2_dopamine_1e-8_siAC9-pool-2ul_20260409.fcs'

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.linewidth':0.6,
                     'xtick.major.width':0.5,'ytick.major.width':0.5})
f=flowio.FlowData(str(FCS)); a=np.reshape(f.events,(-1,f.channel_count)).astype(float)
t=f.text; idx={t.get(f'p{i}s',''):i-1 for i in range(1,int(t['par'])+1)}
FSC=a[:,idx['FSC-A']]; SSC=a[:,idx['SSC-A']]; KO=a[:,idx['KO525-A']]
PE=a[:,idx['PE-A']]; APC=a[:,idx['APC-A']]           # PE=HALO-DRD1, APC=SNAP-DRD2
asinh=lambda x,c=150.0: np.arcsinh(x/c)

lF=np.log10(np.clip(FSC,1,None)); lS=np.log10(np.clip(SSC,1,None)); X=np.column_stack([lF,lS])
seed=(lF>np.percentile(lF,5))&(lF<np.percentile(lF,99))&(lS>np.percentile(lS,5))&(lS<np.percentile(lS,98))
mu=X[seed].mean(0); C=np.cov(X[seed].T); d2=np.einsum('ij,jk,ik->i',X-mu,np.linalg.inv(C),X-mu)
k=2.5; g1=d2<k**2
vals,vecs=np.linalg.eigh(C); o=vals.argsort()[::-1]; vals,vecs=vals[o],vecs[:,o]
ang=np.degrees(np.arctan2(vecs[1,0],vecs[0,0])); w=2*k*np.sqrt(vals[0]); h=2*k*np.sqrt(vals[1])
ko=asinh(KO[g1]); hh,edg=np.histogram(ko,bins=200); ctr=(edg[:-1]+edg[1:])/2
lo=ctr[(ctr>3)&(ctr<6)][np.argmin(hh[(ctr>3)&(ctr<6)])]; g2=g1&(asinh(KO)>lo)
pe_thr=np.percentile(PE[g2],35); apc_thr=np.percentile(APC[g2],35)

fig,ax=plt.subplots(1,3,figsize=(7.2,2.5))
ax[0].hist2d(lF,lS,bins=140,cmap='viridis',cmin=1)
ax[0].add_patch(Ellipse(mu,w,h,angle=ang,fill=False,edgecolor='red',lw=1.1))
ax[0].set_xlabel('FSC-A (log$_{10}$)'); ax[0].set_ylabel('SSC-A (log$_{10}$)')
ax[0].set_title('Cells\n(debris/aggregates excluded)',fontsize=7)
ax[0].text(0.03,0.96,f'{100*g1.mean():.0f}%',transform=ax[0].transAxes,va='top',color='red')
ax[1].hist(asinh(KO[g1]),bins=160,color='0.6'); ax[1].axvline(lo,color='red',lw=1)
ax[1].axvspan(lo,ax[1].get_xlim()[1],color='red',alpha=0.08)
ax[1].set_xlabel('KO525-A'); ax[1].set_ylabel('cells')
ax[1].set_title('Reporter-expressing\n(KO525$^+$)',fontsize=7)
ax[1].text(0.03,0.96,f'{100*g2.sum()/g1.sum():.0f}%',transform=ax[1].transAxes,va='top',color='red')
ax[2].hist2d(asinh(PE[g2]),asinh(APC[g2]),bins=120,cmap='viridis',cmin=1)
ax[2].axvline(asinh(pe_thr),color='red',lw=0.9,ls='--'); ax[2].axhline(asinh(apc_thr),color='red',lw=0.9,ls='--')
ax[2].set_xlabel('HALO-DRD1 surface (PE-A)'); ax[2].set_ylabel('SNAP-DRD2 surface\n(APC-A)')
ax[2].set_title('Surface-receptor gating\n(per batch vs parental neg.)',fontsize=7)
for x in ax: x.tick_params(labelsize=6)
fig.tight_layout()
for ext in ['png','svg','pdf']: fig.savefig(HERE/f'FigS11_gating_strategy.{ext}',dpi=600,bbox_inches='tight')
print('wrote FigS11_gating_strategy.{png,svg,pdf}')
