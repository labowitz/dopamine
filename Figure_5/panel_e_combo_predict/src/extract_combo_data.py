#!/usr/bin/env python3
"""
Extract DRD1+SNAP-DRD2 combo data into a cached .npz.

Reads raw flow .npy files from DataGated_npy/, applies bleedthrough +
gating + the standard reporter-floor normalization, then medians per
(APC-A bin, PE-A bin) for each (condition, DA dose).

Outputs
-------
    data/combo_data.npz  — keys: '{cond}__{dose_idx}__grid', '{cond}__{dose_idx}__n'
    data/combo_meta.json — bin centres, edges, conditions, doses, normalization params
"""
import os
import re
import sys
import json
import glob
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent
DATA_OUT = BUNDLE / 'data'

# Repository root from the .project_root sentinel, so this works from a clone
# at any depth. The previous version reached into the authors' working tree for
# phase_a_loaders.py; that file now ships in _shared/src/ alongside its own
# dependency, qc_diagnostics.py.
REPO_ROOT = next((p for p in (HERE, *HERE.parents)
                  if (p / '.project_root').exists()), BUNDLE.parents[1])
SHARED_SRC = REPO_ROOT / '_shared' / 'src'
sys.path.insert(0, str(SHARED_SRC))

# Gated per-cell arrays, distributed separately. Inside the repository first,
# then beside it.
DATA_NPY = next((c for c in (REPO_ROOT / 'DataGated_npy',
                             REPO_ROOT.parent / 'DataGated_npy',
                             REPO_ROOT.parent.parent / 'DataGated_npy')
                 if c.exists()), None)
if DATA_NPY is None:
    raise SystemExit(
        'Gated data not found: DataGated_npy/\n'
        'Download dopamine_paper_data_npy.zip from the CaltechDATA record\n'
        '(DOI 10.22002/g8586-gk090) and unpack it as DataGated_npy/ at the\n'
        'repository root. See DATA.md.')

from phase_a_loaders import (   # noqa: E402
    bootstrap_fig3_pipeline, BATCH_CUTOFF, DOPAMINE_CONCS, ALL_CONDITIONS,
)

COMBO_WT_DIR = DATA_NPY / 'HALO-DRD1+SNAP-DRD2__dopamine__baseline-siNT'
COMBO_KD_DIR = DATA_NPY / 'HALO-DRD1+SNAP-DRD2__dopamine__siAC-knockdown'
COMBO_TAGS = {
    'WT (siNT)':              None,  # special: from baseline-siNT dir, needle = 'siNT-2ul'
    'AC6 only (siAC7+9)':     'siAC7AC9-pool-2ul',
    'AC7 only (siAC6+9)':     'siAC6AC9-pool-2ul',
    'AC9 only (siAC6+7)':     'siAC6AC7-pool-2ul',
    'AC6+AC7 (siAC9)':        'siAC9-pool-2ul',
    'AC6+AC9 (siAC7)':        'siAC7-pool-2ul',
    'AC7+AC9 (siAC6)':        'siAC6-pool-2ul',
    'Triple KD (siAC6+7+9)':  'siAC6AC7AC9-pool-3ul',
}

def collect_combo_fps_cond(cond_name):
    out = defaultdict(list)
    if cond_name == 'WT (siNT)':
        d_rel = COMBO_WT_DIR; needle = 'siNT-2ul'
    else:
        tag = COMBO_TAGS[cond_name]
        if tag is None:
            return out
        d_rel = COMBO_KD_DIR; needle = tag
    for fp in sorted(glob.glob(str(d_rel / '*.npy'))):
        fn = os.path.basename(fp)
        if needle not in fn:
            continue
        m = re.search(r'(\d{8})', fn)
        if not m or int(m.group(1)) < BATCH_CUTOFF:
            continue
        cm = re.search(r'dopamine_([0-9e.\-]+)_', fn)
        if cm:
            out[float(cm.group(1))].append(fp)
    return out

def main():
    ns = bootstrap_fig3_pipeline()
    REPORTER_BG = ns['REPORTER_BG']; DENOM = ns['DENOM']
    N_PE = ns['N_PE']; N_APC = ns['N_APC']
    pea_centres = np.asarray(ns['pea_centres']); apc_centres = np.asarray(ns['apc_centres'])
    pea_edges = np.asarray(ns['pea_edges']); apc_edges = np.asarray(ns['apc_edges'])
    PEA_THRESH = ns['PEA_THRESH']; PEA_MAX = ns['PEA_MAX']; APC_THRESH = ns['APC_THRESH']
    CIT_GATE = ns['CIT_GATE']; KO_GATE = ns['KO_GATE']
    f_contam = np.asarray(ns['f_contam'])
    CONTAM_RESPONSE = ns.get('CONTAM_RESPONSE', 0.0)
    load_file = ns['load_file']
    correct_bleedthrough = ns['correct_bleedthrough']

    print(f'REPORTER_BG={REPORTER_BG:.4f}  DENOM={DENOM:.4f}')
    print(f'N_APC={N_APC} N_PE={N_PE}')
    print(f'apc_centres: {apc_centres}')
    print(f'pea_centres: {pea_centres}')

    out_dict = {}
    for cond in ALL_CONDITIONS:
        fps_by_da = collect_combo_fps_cond(cond)
        for ci, da in enumerate(DOPAMINE_CONCS):
            fps = fps_by_da.get(da, [])
            grid = np.full((N_APC, N_PE), np.nan)
            n_grid = np.zeros((N_APC, N_PE), dtype=int)
            if fps:
                all_pe, all_apc, all_r = [], [], []
                for fp in fps:
                    d = load_file(fp)
                    pe, apc = correct_bleedthrough(d['PE-A'], d['APC-A'])
                    cit = d['Citrine']; ko = d['KO525']
                    g = ((pe > PEA_THRESH) & (pe <= PEA_MAX) & (apc > APC_THRESH) &
                         (ko > KO_GATE) & (cit > CIT_GATE))
                    if g.sum() == 0:
                        continue
                    ratio = cit[g] / ko[g]
                    y = (ratio - REPORTER_BG) / DENOM
                    all_pe.append(np.log10(np.maximum(pe[g], 1)))
                    all_apc.append(np.log10(np.maximum(apc[g], 1)))
                    all_r.append(y)
                if all_pe:
                    p = np.concatenate(all_pe); a = np.concatenate(all_apc); r = np.concatenate(all_r)
                    for i in range(N_APC):
                        for j in range(N_PE):
                            mask = ((a >= apc_edges[i]) & (a < apc_edges[i+1]) &
                                    (p >= pea_edges[j]) & (p < pea_edges[j+1]))
                            n = int(mask.sum())
                            if n >= 50:
                                grid[i, j] = float(np.median(r[mask]))
                                n_grid[i, j] = n
            out_dict[f'{cond}__{ci}__grid'] = grid
            out_dict[f'{cond}__{ci}__n'] = n_grid
            print(f'  {cond:<28s}  DA={da:.0e}  finite={int(np.isfinite(grid).sum())}/{N_APC*N_PE}')

    np.savez_compressed(DATA_OUT / 'combo_data.npz', **out_dict)
    meta = {
        'REPORTER_BG': REPORTER_BG, 'DENOM': DENOM,
        'N_PE': N_PE, 'N_APC': N_APC,
        'pea_centres': pea_centres.tolist(), 'pea_edges': pea_edges.tolist(),
        'apc_centres': apc_centres.tolist(), 'apc_edges': apc_edges.tolist(),
        'f_contam': f_contam.tolist(), 'CONTAM_RESPONSE': float(CONTAM_RESPONSE),
        'doses': [float(d) for d in DOPAMINE_CONCS],
        'conditions': list(ALL_CONDITIONS),
        'note': 'DRD1+SNAP-DRD2 combo plates; gridded medians of (Cit/KO − REPORTER_BG)/DENOM '
                'per (APC-A bin, PE-A bin), aggregated across new-batch dates per condition.',
    }
    with open(DATA_OUT / 'combo_meta.json', 'w') as f:
        json.dump(meta, f, indent=2)
    print(f'\nSaved {DATA_OUT}/combo_data.npz')
    print(f'Saved {DATA_OUT}/combo_meta.json')

if __name__ == '__main__':
    main()
