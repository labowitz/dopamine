#!/usr/bin/env python3
"""
Phase A loaders — pure data extraction module.

Two sides:
  - DRD1-only + siAC                (NO forskolin, Gs-only, constrains n_i, K_i)
  - DRD2-only + 10 µM FSK + siAC    (saturating Gs from FSK, constrains ε_i)

NO model fitting in this module. Just extraction + reliability mask + shape
diagnostics.  See `phase_a_diagnose.py` for the calling script.

Conventions inherited from existing pipelines:

  * DRD1-only side  → mirrors `panel_4_core_sanity_drd1_only.py`
        - Bootstraps Fig 3 v3 pipeline for REPORTER_BG, DENOM, pea_edges,
          f_contam, CONTAM_RESPONSE, gates, MIN_CELLS_PER_BIN.
        - new-batch only (BATCH_CUTOFF = 20260214).
        - No APC gate (DRD1-only plates have no SNAP-DRD2 stain).

  * DRD2+FSK side    → mirrors `panel_4_core_drd2_only_check.py`
        - Per-row linear FSK-drift correction (Fig 2c PTX style).
        - Own log-spaced 9-bin PE-A scheme (HALO-DRD2 PE-A range).
        - Drops the 2026-04-21 short-incubation siAC6+7 plate.

Reliability mask (applied here, not at fit time):
  - n_cells < MIN_CELLS_PER_BIN              → drop
  - f_contam[bin] > 0.5                       → drop (low-PE-A junk)
  - vehicle (DA=0) > VEHICLE_CEILING_FRAC × 1 → drop (sensor saturation,
                                                 DRD1-only side only)

8 conditions on the DRD1-only side (all complete + replicated).
7 conditions on the DRD2+FSK side (siAC9 has n=1, siAC6+7 has 1 good plate).
"""

from __future__ import annotations

import sys
import os
import re
import glob
from pathlib import Path
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
import pandas as pd

# Vendored into the deposit at _shared/src/ on 26 Nov 2026. Previously this
# lived at Fig2_6/_shared_extraction/ in the authors' working tree and resolved
# ROOT as parents[2]. Now resolved from the .project_root sentinel so it works
# from a clone at any depth.
_HERE  = Path(__file__).resolve().parent
ROOT   = next((p for p in (_HERE, *_HERE.parents)
               if (p / '.project_root').exists()), _HERE.parents[1])
SRC    = ROOT / '_shared' / 'src'
DATA   = next((c for c in (ROOT / 'DataGated_npy',
                           ROOT.parent / 'DataGated_npy',
                           ROOT.parent.parent / 'DataGated_npy')
               if c.exists()), ROOT / 'DataGated_npy')
PARAMS = ROOT / 'params'   # not used for extraction; kept for compat

sys.path.insert(0, str(SRC))
import qc_diagnostics as qc  # noqa: E402

# ──────────────────────────────────────────────────────────────────
# Hard-coded constants — never re-derived in this module
# ──────────────────────────────────────────────────────────────────
BATCH_CUTOFF = 20260214          # new-batch only
VEHICLE_CEILING_FRAC = 0.55      # sensor-saturation threshold (DRD1-only)
CONTAM_FRAC_DROP = 0.20          # drop bins where >20% contaminated
                                 # (tightened 2026-05-01 from 0.5 — at 0.5 the
                                 #  lowest kept bin had 28% contamination and
                                 #  the model consistently over-predicted signal
                                 #  there; 0.2 drops PE-A ~460 bin and improves
                                 #  fit cleanliness)
DROP_BAD_FSK_PLATE = '20260421'  # short-incubation, never plateaued

# DRD2+FSK side bin scheme (matches panel_4_core_drd2_only_check.py)
N_BINS_DRD2 = 9                  # log-spaced PE-A bins on DRD2+FSK side
LOW_PEA_THRESH_DRD2 = 400.0      # non-responder cells per well
LOW_PEA_MIN_N_DRD2  = 30         # min non-responders for fsk-drift fit
PEA_MIN_FOR_SIG_DRD2 = 120.0     # ignore very low PE-A bins (contam)

# DRD2 siAC pool tags + the WT siNT folder
TAGS_DRD2_FSK = {
    'WT (siNT)':             None,                          # special: separate folder
    'AC6 only (siAC7+9)':    'siAC7AC9-pool-2ul',
    'AC7 only (siAC6+9)':    None,                          # not measured (DRD1+combo only)
    'AC9 only (siAC6+7)':    'siAC6AC7-pool-2ul',
    'AC6+AC7 (siAC9)':       'siAC9-pool-2ul',
    'AC6+AC9 (siAC7)':       'siAC7-pool-2ul',
    'AC7+AC9 (siAC6)':       'siAC6-pool-2ul',
    'Triple KD (siAC6+7+9)': 'siAC6AC7AC9-pool-3ul',
}
DRD2_SIAC_DIR = 'HALO-DRD2__dopamine__siAC-knockdown+forskolin'
DRD2_WT_DIR   = 'HALO-DRD2__dopamine__baseline-siNT+forskolin'

# DRD1 siAC pool tags
TAGS_DRD1 = {
    'WT (siNT)':             None,                         # separate folder
    'AC6 only (siAC7+9)':    'siAC7AC9-pool-2ul',
    'AC7 only (siAC6+9)':    'siAC6AC9-pool-2ul',
    'AC9 only (siAC6+7)':    'siAC6AC7-pool-2ul',
    'AC6+AC7 (siAC9)':       'siAC9-pool-2ul',
    'AC6+AC9 (siAC7)':       'siAC7-pool-2ul',
    'AC7+AC9 (siAC6)':       'siAC6-pool-2ul',
    'Triple KD (siAC6+7+9)': 'siAC6AC7AC9-pool-3ul',
}
DRD1_KD_DIR = 'HALO-DRD1__dopamine__siAC-knockdown'
DRD1_WT_DIR = 'HALO-DRD1__dopamine__baseline-siNT'

ALL_CONDITIONS = list(TAGS_DRD1.keys())          # 8 conditions
DOPAMINE_CONCS = [0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]

# ──────────────────────────────────────────────────────────────────
# qPCR per-condition AC fractions — Jan's scheme (2026-05-01)
# ──────────────────────────────────────────────────────────────────
# Use canonical WT AC fractions × per-gene KD retention.  IGNORE
# qPCR-measured cross-regulation (e.g. AC9 cross-up in siAC7) at the
# mRNA level — these may not translate functionally and were giving the
# fit an artificial knob (ε_9) to absorb the Gβγ signal.
#
# Canonical WT fractions (qPCR Run 7 mean, MODEL_PARAMETERS.txt):
#   F6_WT = 0.656,  F7_WT = 0.113,  F9_WT = 0.231
#
# Direct on-target KD efficiencies (qPCR Run 7):
#   siAC6:    AC6 → 0.30 (70% KD)
#   siAC7:    AC7 → 0.38 (62% KD)
#   siAC9:    AC9 → 0.32 (68% KD)
#   siAC6+7:  AC6 → 0.43, AC7 → 0.62  (less efficient in doubles)
#   siAC6+9:  AC6 → 0.48, AC9 → 0.26
#   siAC7+9:  AC7 → 0.50, AC9 → 0.29
#   Triple:   AC6 → 0.30, AC7 → 0.38, AC9 → 0.32  (use canonical singles —
#                qPCR for triple is ns due to high variance / low n)
#
# Format: (F6, F7, F9, total_pool)
#   F's are ABSOLUTE (not within-condition normalized).  pool = sum(F).
#   For DRD1-only side use F directly.  For DRD2+FSK side normalize to
#   F_norm = F / pool (data is per-condition normalized to FSK plateau).
# ──────────────────────────────────────────────────────────────────
F6_WT, F7_WT, F9_WT = 0.656, 0.113, 0.231

# Which ACs are KD'd in each condition?  (1 = WT-level, 0 = KD'd)
# At fit time, KD'd genes get retention = η (a fitted parameter,
# typically ~0.05 = 95% functional KD).
KD_PRESENT = {
    # condition                  AC6_present, AC7_present, AC9_present
    'WT (siNT)':                (1, 1, 1),
    'AC6 only (siAC7+9)':       (1, 0, 0),
    'AC7 only (siAC6+9)':       (0, 1, 0),
    'AC9 only (siAC6+7)':       (0, 0, 1),
    'AC6+AC7 (siAC9)':          (1, 1, 0),
    'AC6+AC9 (siAC7)':          (1, 0, 1),
    'AC7+AC9 (siAC6)':          (0, 1, 1),
    'Triple KD (siAC6+7+9)':    (0, 0, 0),
}

def fractions_from_eta(cond, eta):
    """Compute (F6, F7, F9, pool) for a condition given η.

    F_i = F_i_WT × (1 if intact else η).
    Pool = sum(F_i).  Returns absolute F's; for normalized data,
    divide by pool.
    """
    p6, p7, p9 = KD_PRESENT[cond]
    r6 = 1.0 if p6 else eta
    r7 = 1.0 if p7 else eta
    r9 = 1.0 if p9 else eta
    F6 = F6_WT * r6
    F7 = F7_WT * r7
    F9 = F9_WT * r9
    return F6, F7, F9, F6 + F7 + F9

# Backward-compat: QPCR_PERTURBED at η = 0.05 (the published-fit value).
# Code that needs it static can use this; the fit overrides via
# `fractions_from_eta(cond, P['eta'])`.
QPCR_PERTURBED = {cond: fractions_from_eta(cond, 0.05)
                  for cond in KD_PRESENT}

# ──────────────────────────────────────────────────────────────────
# Bootstrap Fig 3 pipeline for REPORTER_BG, pea_edges, f_contam, etc.
# ──────────────────────────────────────────────────────────────────
def bootstrap_fig3_pipeline():
    """Run Fig 3 v3 setup; return namespace dict with all shared constants.

    THESIS-TREE PATH PATCH: Fig 3 v3 generator script lives in the thesis
    tree at Fig2_5/data_pipeline/generate_fig3_v3.py (was at
    main-project Figure_3/archive/v3_pre_rework_2026-04-12/).
    """
    # The deposit ships this at Figure_4/data_pipeline/. The authors' tree also
    # held an older copy at Fig2_5/data_pipeline/ carrying the superseded AC
    # fractions; the deposit copy is the corrected 24 Nov 2026 one and is
    # preferred. Only gating and binning constants are read out of here, so the
    # fraction correction does not affect the extraction either way.
    fig3_script = next(
        (c for c in (ROOT / 'Figure_4' / 'data_pipeline' / 'generate_fig3_v3.py',
                     ROOT / 'Fig2_5' / 'data_pipeline' / 'generate_fig3_v3.py',
                     ROOT.parent / 'Fig2_5' / 'data_pipeline' / 'generate_fig3_v3.py')
         if c.exists()), None)
    if fig3_script is None:
        raise SystemExit(
            'generate_fig3_v3.py not found under '
            f'{ROOT}/Figure_4/data_pipeline/. It sets the shared gating and '
            'binning constants and is required by this loader.')
    text = fig3_script.read_text()
    for marker in ['# 9. MAIN FIGURE', '# 7. MAIN FIGURE', '# MAIN FIGURE']:
        try:
            cut = text.index(marker)
            break
        except ValueError:
            continue
    else:
        cut = len(text)
    fake_file = str(fig3_script)
    ns = {'__name__': '__phase_a_loaders__', '__file__': fake_file}
    exec(compile(text[:cut], str(fig3_script), 'exec'), ns)
    return ns

# ──────────────────────────────────────────────────────────────────
# DRD1-only side — adapted from panel_4_core_sanity_drd1_only.py
# ──────────────────────────────────────────────────────────────────
def _file_date(fp):
    m = re.search(r'(\d{8})', os.path.basename(fp))
    return int(m.group(1)) if m else 0

def collect_drd1_fps(cond_name):
    """Return {conc: [fps...]} for this condition, new-batch only."""
    out = defaultdict(list)
    if cond_name == 'WT (siNT)':
        for fp in sorted(glob.glob(str(DATA / DRD1_WT_DIR / '*.npy'))):
            fn = os.path.basename(fp)
            if 'siNT-0ul' not in fn:
                continue
            if _file_date(fp) < BATCH_CUTOFF:
                continue
            cm = re.search(r'dopamine_([0-9e.\-]+)_', fn)
            if cm:
                out[float(cm.group(1))].append(fp)
    else:
        tag = TAGS_DRD1[cond_name]
        if tag is None:
            return out
        for fp in sorted(glob.glob(str(DATA / DRD1_KD_DIR / '*.npy'))):
            fn = os.path.basename(fp)
            if tag not in fn:
                continue
            if _file_date(fp) < BATCH_CUTOFF:
                continue
            cm = re.search(r'dopamine_([0-9e.\-]+)_', fn)
            if cm:
                out[float(cm.group(1))].append(fp)
    return out

def extract_drd1_per_bin(cond_name, ns):
    """For one condition, return dict with:
         conc            : (n_conc,) DA values
         pea_centres     : (N_PE,)
         medians         : (n_conc, N_PE) — median ratio_norm per (conc, bin)
         n_cells         : (n_conc, N_PE) — cell count per (conc, bin)
         n_dates         : int — distinct dates contributing
       NaN where bin had < MIN_CELLS_PER_BIN.
    """
    fps_by_c = collect_drd1_fps(cond_name)
    pea_edges = ns['pea_edges']
    pea_centres = np.asarray(ns['pea_centres'])
    N_PE = ns['N_PE']
    PEA_THRESH = ns['PEA_THRESH']
    PEA_MAX    = ns['PEA_MAX']
    CIT_GATE   = ns['CIT_GATE']
    KO_GATE    = ns['KO_GATE']
    MIN_CELLS_PER_BIN = ns['MIN_CELLS_PER_BIN']
    REPORTER_BG = ns['REPORTER_BG']
    DENOM       = ns['DENOM']
    load_file   = ns['load_file']
    correct_bleedthrough = ns['correct_bleedthrough']

    medians = np.full((len(DOPAMINE_CONCS), N_PE), np.nan)
    n_cells = np.zeros((len(DOPAMINE_CONCS), N_PE), dtype=int)
    dates_seen = set()

    for ci, c in enumerate(DOPAMINE_CONCS):
        fps = fps_by_c.get(c, [])
        if not fps:
            continue
        all_pe, all_r = [], []
        for fp in fps:
            dates_seen.add(_file_date(fp))
            d = load_file(fp)
            pe, _apc = correct_bleedthrough(d['PE-A'], d['APC-A'])
            cit, ko = d['Citrine'], d['KO525']
            g = ((pe > PEA_THRESH) & (pe <= PEA_MAX) &
                 (ko > KO_GATE) & (cit > CIT_GATE))
            ratio = cit[g] / ko[g]
            y = (ratio - REPORTER_BG) / DENOM
            all_pe.append(np.log10(np.maximum(pe[g], 1)))
            all_r.append(y)
        if not all_pe:
            continue
        p = np.concatenate(all_pe)
        r = np.concatenate(all_r)
        for j in range(N_PE):
            m = (p >= pea_edges[j]) & (p < pea_edges[j+1])
            n = int(m.sum())
            n_cells[ci, j] = n
            if n >= MIN_CELLS_PER_BIN:
                medians[ci, j] = float(np.median(r[m]))

    return {
        'conc': np.asarray(DOPAMINE_CONCS),
        'pea_centres': pea_centres,
        'medians': medians,
        'n_cells': n_cells,
        'n_dates': len(dates_seen),
    }

def extract_drd1_per_bin_per_date(cond_name, ns):
    """Like extract_drd1_per_bin but tracks per-date medians, so we can
    compute SEM across replicate plates.

    Returns dict with:
        conc, pea_centres, n_dates as before, plus:
        per_date_medians : (n_dates, n_conc, N_PE) — median per (date, conc, bin)
        date_list        : list of date ints, length n_dates
        mean_across_dates: (n_conc, N_PE) — mean of per-date medians
        sem_across_dates : (n_conc, N_PE) — sem of per-date medians (NaN if n<2)
        n_cells          : (n_conc, N_PE) — total cell count across dates
    """
    fps_by_c = collect_drd1_fps(cond_name)
    pea_edges = ns['pea_edges']
    pea_centres = np.asarray(ns['pea_centres'])
    N_PE = ns['N_PE']
    PEA_THRESH = ns['PEA_THRESH']
    PEA_MAX    = ns['PEA_MAX']
    CIT_GATE   = ns['CIT_GATE']
    KO_GATE    = ns['KO_GATE']
    MIN_CELLS_PER_BIN = ns['MIN_CELLS_PER_BIN']
    REPORTER_BG = ns['REPORTER_BG']
    DENOM       = ns['DENOM']
    load_file   = ns['load_file']
    correct_bleedthrough = ns['correct_bleedthrough']

    # First pass: collect dates seen
    all_dates = set()
    for fps in fps_by_c.values():
        for fp in fps:
            all_dates.add(_file_date(fp))
    date_list = sorted(all_dates)
    n_dates = len(date_list)
    date_idx = {d: i for i, d in enumerate(date_list)}

    per_date_medians = np.full((n_dates, len(DOPAMINE_CONCS), N_PE), np.nan)
    n_cells = np.zeros((len(DOPAMINE_CONCS), N_PE), dtype=int)

    # Per (date, conc), collect cells then bin
    for ci, c in enumerate(DOPAMINE_CONCS):
        for d_int in date_list:
            d_i = date_idx[d_int]
            fps = [fp for fp in fps_by_c.get(c, []) if _file_date(fp) == d_int]
            if not fps:
                continue
            all_pe, all_r = [], []
            for fp in fps:
                d = load_file(fp)
                pe, _apc = correct_bleedthrough(d['PE-A'], d['APC-A'])
                cit, ko = d['Citrine'], d['KO525']
                g = ((pe > PEA_THRESH) & (pe <= PEA_MAX) &
                     (ko > KO_GATE) & (cit > CIT_GATE))
                ratio = cit[g] / ko[g]
                y = (ratio - REPORTER_BG) / DENOM
                all_pe.append(np.log10(np.maximum(pe[g], 1)))
                all_r.append(y)
            if not all_pe:
                continue
            p = np.concatenate(all_pe)
            r = np.concatenate(all_r)
            for j in range(N_PE):
                m = (p >= pea_edges[j]) & (p < pea_edges[j+1])
                n = int(m.sum())
                n_cells[ci, j] += n
                if n >= MIN_CELLS_PER_BIN:
                    per_date_medians[d_i, ci, j] = float(np.median(r[m]))

    # Mean and SEM across dates per (conc, bin)
    with np.errstate(invalid='ignore'):
        mean_across = np.nanmean(per_date_medians, axis=0)
        n_valid_dates = np.sum(np.isfinite(per_date_medians), axis=0)
        std_across = np.nanstd(per_date_medians, axis=0, ddof=1)
        sem_across = np.where(n_valid_dates >= 2,
                              std_across / np.sqrt(np.maximum(n_valid_dates, 1)),
                              np.nan)

    return {
        'conc': np.asarray(DOPAMINE_CONCS),
        'pea_centres': pea_centres,
        'per_date_medians': per_date_medians,
        'date_list': date_list,
        'mean_across_dates': mean_across,
        'sem_across_dates': sem_across,
        'n_valid_dates': n_valid_dates,
        'n_cells': n_cells,
        'n_dates': n_dates,
    }

def reliability_mask_drd1(extracted, ns):
    """Compute reliability mask for DRD1-only side.

    Returns boolean (n_conc, N_PE):
      True  = include in fit
      False = drop

    Drop criteria:
      - bin's vehicle (DA=0) signal > VEHICLE_CEILING_FRAC × 1 (sensor sat)
      - f_contam[bin] > CONTAM_FRAC_DROP (low-PE-A junk)
      - n_cells < MIN_CELLS_PER_BIN (already NaN'd in extract; redundant safety)
    """
    medians = extracted['medians']
    f_contam = np.asarray(ns['f_contam'])
    n_conc, N_PE = medians.shape
    mask = np.ones_like(medians, dtype=bool)

    # contamination filter (per-bin)
    contam_ok = f_contam <= CONTAM_FRAC_DROP
    mask &= contam_ok[None, :]

    # NaN'd bins (insufficient cells)
    mask &= np.isfinite(medians)

    # sensor-saturation: any bin with vehicle (DA=0) signal > threshold
    if 0 in DOPAMINE_CONCS:
        vidx = DOPAMINE_CONCS.index(0)
        vehicle = medians[vidx, :]
        sat_bins = np.isfinite(vehicle) & (vehicle > VEHICLE_CEILING_FRAC)
        mask[:, sat_bins] = False

    return mask

# ──────────────────────────────────────────────────────────────────
# DRD2+FSK side — adapted from panel_4_core_drd2_only_check.py
# ──────────────────────────────────────────────────────────────────
WELL_PREFIX_RE = re.compile(r'^([A-H])(\d{1,2})_')

def _parse_well(fname):
    m = WELL_PREFIX_RE.match(fname)
    if not m:
        return None, None
    return m.group(1), int(m.group(2))

def collect_drd2fsk_fps(cond_name):
    """Return [(fp, date, conc, row_letter, col), ...] for this condition.

    Drops the bad-FSK 20260421 plate for siAC6+7.
    """
    tag = TAGS_DRD2_FSK[cond_name]
    if tag is None and cond_name != 'WT (siNT)':
        return []
    if cond_name == 'WT (siNT)':
        d_rel = DRD2_WT_DIR
        needle = 'siNT-0ul+forskolin'
    else:
        d_rel = DRD2_SIAC_DIR
        needle = tag
    out = []
    for fp in sorted(glob.glob(str(DATA / d_rel / '*.npy'))):
        fn = os.path.basename(fp)
        if needle not in fn:
            continue
        # Drop the bad-FSK plate
        if DROP_BAD_FSK_PLATE in fn:
            continue
        cm = re.search(r'dopamine_([0-9e.\-]+)_', fn)
        if not cm:
            continue
        dm = re.search(r'(\d{8})\.npy$', fn)
        date_str = dm.group(1) if dm else 'unknown'
        rl, cl = _parse_well(fn)
        out.append((fp, date_str, float(cm.group(1)), rl, cl))
    return out

def compute_drd2fsk_bin_edges(ns_for_norm):
    """Build N_BINS_DRD2 log-spaced PE-A bin edges from pooled DRD2+FSK PE-A range."""
    pooled = []
    for d_rel in [DRD2_WT_DIR, DRD2_SIAC_DIR]:
        for fp in sorted(glob.glob(str(DATA / d_rel / '*.npy'))):
            try:
                data = qc.load_and_gate(fp)
                pea = data['channels'].get('PE-A')
                if pea is not None:
                    pooled.append(pea)
            except Exception:
                continue
    pooled = np.concatenate(pooled)
    lo = np.percentile(pooled, 2.0)
    hi = np.percentile(pooled, 95.0)
    edges = np.logspace(np.log10(max(lo, 1.0)), np.log10(hi), N_BINS_DRD2 + 1)
    centres = np.sqrt(edges[:-1] * edges[1:])
    return edges, centres

PLATEAU_COLS_DRD2_FSK = (7,)  # cols where FSK is at plateau → use per-well anchor

def extract_drd2fsk_per_bin(cond_name, bin_edges, bin_centres, ns_for_norm):
    """Extract DRD2+FSK per-bin medians with per-row linear FSK-drift correction.

    Recipe (canonical, "v5b"):
        per (date, row) linear fit α + β·col over cols 1-6 of the per-well
        low-PE-A anchor.
        cols 1-6 are rescaled by 1/(α + β·col) — the linear-fit anchor.
        col 7 (highest dose, last well in row) is rescaled by 1/a_observed
        (its own per-well anchor), because by col 7 forskolin has reached
        plateau and there is no drift left to correct. The per-row linear
        fit excludes col 7 from the regression so plateau values do not
        flatten the slope and bias the estimate at earlier cols.

    Returns dict including row_fits + per_well_anchor for diagnostics.
    """
    REPORTER_BG = ns_for_norm['REPORTER_BG']
    FSK_CEILING = ns_for_norm.get('FSK_CEILING', 20.74)
    DENOM = FSK_CEILING - REPORTER_BG

    fps = collect_drd2fsk_fps(cond_name)
    plateau_set = set(PLATEAU_COLS_DRD2_FSK)

    # Pass 1: per-well low-PE-A anchor in ratio_norm space
    per_well_anchor = {}
    per_well_meta   = {}
    for fp, date_str, conc, rl, cl in fps:
        try:
            data = qc.load_and_gate(fp)
        except Exception:
            continue
        pea = data['channels'].get('PE-A')
        ratio = data.get('ratio')
        if pea is None or ratio is None:
            per_well_anchor[fp] = None
        else:
            low_mask = pea < LOW_PEA_THRESH_DRD2
            if int(low_mask.sum()) >= LOW_PEA_MIN_N_DRD2:
                low_ratio_norm = (float(np.median(ratio[low_mask])) - REPORTER_BG) / DENOM
                per_well_anchor[fp] = float(low_ratio_norm)
            else:
                per_well_anchor[fp] = None
        per_well_meta[fp] = (date_str, conc, rl, cl)

    # Pass 1b: per-(date, row) linear fit of anchor vs col over NON-plateau cols
    row_fits = {}
    row_groups = {}
    for fp, (date_str, conc, rl, cl) in per_well_meta.items():
        if rl is None or cl is None:
            continue
        a = per_well_anchor.get(fp)
        row_groups.setdefault((date_str, rl), []).append((cl, a, fp))
    for key, wells in row_groups.items():
        valid = [(c, a) for (c, a, _) in wells
                 if c not in plateau_set
                 and a is not None and np.isfinite(a) and a > 0]
        if len(valid) >= 3:
            xs = np.array([c for c, _ in valid], dtype=float)
            ys = np.array([a for _, a in valid], dtype=float)
            beta, alpha = np.polyfit(xs, ys, 1)
            row_fits[key] = (float(alpha), float(beta))
        else:
            row_fits[key] = None

    def _fsk_scale(fp):
        date_str, conc, rl, cl = per_well_meta[fp]
        # Plateau cols → use the well's own observed anchor (no drift correction)
        if cl in plateau_set:
            a = per_well_anchor.get(fp)
            if a is not None and a > 1e-6:
                return 1.0 / a
            return 1.0
        # Ramp cols → linear-fit anchor
        fit = row_fits.get((date_str, rl))
        if fit is not None and cl is not None:
            alpha, beta = fit
            a_fit = alpha + beta * cl
            if a_fit > 1e-6:
                return 1.0 / a_fit
        a = per_well_anchor.get(fp)
        if a is not None and a > 1e-6:
            return 1.0 / a
        return 1.0

    # Pass 2: bin per-well, apply fsk_scale, aggregate to medians
    rows = []
    dates_seen = set()
    for fp, (date_str, conc, rl, cl) in per_well_meta.items():
        try:
            data = qc.load_and_gate(fp)
        except Exception:
            continue
        dates_seen.add(date_str)
        fsk_scale = _fsk_scale(fp)
        bins = qc.bin_cells(data, bin_edges, channel='PE-A', min_cells=100)
        for b in bins:
            y_norm_raw = (b['ratio_median'] - REPORTER_BG) / DENOM
            rows.append({
                'date': date_str, 'conc': conc,
                'row': rl, 'col': cl,
                'bin_id': b['bin_id'], 'bin_center': b['bin_center'],
                'n_cells': b['n_cells'],
                'ratio_norm_raw': y_norm_raw,
                'fsk_scale': fsk_scale,
                'ratio_norm': y_norm_raw * fsk_scale,
            })
    df = pd.DataFrame(rows)

    # Aggregate per (bin_id, conc) → mean over reps/dates
    medians = np.full((len(DOPAMINE_CONCS), len(bin_centres)), np.nan)
    n_cells = np.zeros((len(DOPAMINE_CONCS), len(bin_centres)), dtype=int)
    sems    = np.full((len(DOPAMINE_CONCS), len(bin_centres)), np.nan)
    if not df.empty:
        for ci, c in enumerate(DOPAMINE_CONCS):
            for j in range(len(bin_centres)):
                sel = df[(df['bin_id'] == j) & (np.isclose(df['conc'], c))]
                if not sel.empty:
                    vals = sel['ratio_norm'].dropna().values
                    if len(vals) > 0:
                        medians[ci, j] = float(np.mean(vals))
                        n_cells[ci, j] = int(sel['n_cells'].sum())
                        if len(vals) > 1:
                            sems[ci, j] = float(np.std(vals, ddof=1) / np.sqrt(len(vals)))

    return {
        'conc': np.asarray(DOPAMINE_CONCS),
        'pea_centres': np.asarray(bin_centres),
        'medians': medians,
        'n_cells': n_cells,
        'sems': sems,
        'n_dates': len(dates_seen),
        'row_fits': row_fits,
        'per_well_anchor': per_well_anchor,
        'df_long': df,
    }

def reliability_mask_drd2fsk(extracted, bin_centres):
    """Drop very-low-PE-A bins (contam-dominated, no DRD2 surface) and NaN'd bins."""
    medians = extracted['medians']
    n_conc, N_PE = medians.shape
    mask = np.ones_like(medians, dtype=bool)
    mask &= np.isfinite(medians)
    # Drop bins with PE-A centre below PEA_MIN_FOR_SIG_DRD2
    low_pe = bin_centres < PEA_MIN_FOR_SIG_DRD2
    mask[:, low_pe] = False
    return mask
