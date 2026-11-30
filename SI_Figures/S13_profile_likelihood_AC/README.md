# Supplementary Figure S8 — Profile-likelihood identifiability of the joint per-AC fit

Profile-likelihood scans for the 15-parameter joint per-AC integration model (Fig. 5C) and
the DRD2 Gαi-inhibition fit (Fig. 5D). Each parameter is pinned on a grid while the rest are
refit; Δχ² vs the pinned value shows whether the parameter is individually identifiable. The
scans document the practically-identifiable-but-individually-non-identifiable ("sloppy")
regime discussed in the text.

## Regenerate
    python3 profile_likelihood.py            # per-AC joint fit (Panel C parameters)
    python3 profile_likelihood_panelD.py     # DRD2 Gαi-inhibition fit (Panel D parameters)
Outputs (grids + figure) are written to `outputs/`.

## Files
  profile_likelihood.py         per-AC joint-fit profile-likelihood scans
  profile_likelihood_panelD.py  DRD2 Gαi-inhibition profile-likelihood scans
  outputs/                      per-profile CSVs + rendered figure

Caption: see `../SI_CAPTIONS_DRAFT.md` (Figure S8).
