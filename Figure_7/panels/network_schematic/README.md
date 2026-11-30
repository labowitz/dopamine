# Fig 2.7 panel c — Antagonistic-pair signaling schematic with AC integration

**Status:** Python skeleton — refine layout in Affinity Designer, like Fig 2.1a.

## What this panel shows

Five-tier integration cartoon explaining how a neuron with co-expressed
Gs and Gi receptors processes the antagonistic input through different
adenylyl cyclase isoforms.

```
Tier 0 (Ligand)        Dopamine (or other ligand)
                                  │
Tier 1 (Receptor)         DRD1 DRD5  DRD2 DRD3 DRD4
                                  │
Tier 2 (Transducer)         Gαs    Gαi    Gβγ     ← Gβγ added vs Fig 2.1a
                                  │
Tier 3 (Effector)        AC1 AC5 AC6 │ AC2 AC4 AC7 │ AC3 AC8 │ AC9
                         (grouped by functional class)
                                  │
Tier 4 (Output)               cAMP
```

Mechanism encoded in edge style:
- Solid arrow ("→") = stimulation (Gαs → all ACs; Gβγ → AC2/AC4/AC7).
- T-bar ("⊣") = inhibition (Gαi → AC5/AC6/AC1; Gβγ → AC1).
- Edge color matches the transducer family: orange Gs, blue Gi, purple Gβγ.
- Receptor → Gα edges keep Fig 2.1a's rank styling (solid = primary,
  dashed = secondary), pulled from the same GPCRdb consensus dataset
  but collapsed to two family nodes (Gαs / Gαi) for visual clarity.

AC isoforms are colored by functional group, matching panels a + b:
- Gs-Gi integrator (orange) — AC5, AC6 (Gαs stim, Gαi inhibits at catalytic core)
- Gβγ-attenuator (dark indigo) — AC1 (Ca/CaM stim; Gαi *and* Gβγ both inhibit)
- Gβγ-amplifier (purple) — AC2, AC4, AC7 (Gαs stim, Gβγ amplifies)
- Ca²⁺-driven (blue) — AC3, AC8 (Gi-blind; Ca²⁺ is the input)
- Weak Gs activator (teal) — AC9 (weak Gs stim, calcineurin-inhibited)

## How it's made

Same workflow as Fig 2.1a: Python generates a NetworkX-style skeleton
with auto-laid-out nodes and edges, exports SVG/PDF/PNG. The final
publication version is hand-refined in Affinity Designer.

## Files

```
panel_c_schematic/
├── README.md                this file
├── Fig2_7c_schematic.py     skeleton renderer
├── Fig2_7c_schematic.svg    vector skeleton (drop into Affinity)
├── Fig2_7c_schematic.pdf    vector skeleton (alt format)
└── Fig2_7c_schematic.png    raster preview
```

## Run

```bash
cd panel_c_schematic
python Fig2_7c_schematic.py
```

The script reuses the GPCRdb data file at
`data/neurotransmitter_couplings.xlsx` (same as Fig 2.1a). Receptor → Gα
edges are derived from the same coupling-rank scoring; the new Gαi/Gβγ →
AC edges are encoded by mechanism in the AC functional-group section of
the script.

## Design decisions

- **Gα subunits collapsed to family nodes (Gαs / Gαi).** Fig 2.1a shows
  the seven brain-relevant Gα subunits individually because that's its
  point — receptor coupling diversity. Here the integration logic at the
  AC layer is the point, and showing 7+ subunits would make the bottom
  half illegible. A reader who wants subunit-level detail can refer back
  to Fig 2.1a.
- **Gβγ as a third transducer node.** Every Gi-receptor activation
  releases both Gαi (which directly inhibits AC5/AC6/AC1) AND Gβγ (which
  separately stimulates AC2/AC4/AC7 and inhibits AC1). The schematic
  surfaces this dual output.
- **AC9 placed under "Weak Gs activator" rather than Gi-insensitive
  bracket.** Mechanistically AC9 is also Gi-insensitive, but its defining
  feature for thesis purposes is forskolin-insensitivity and weak Gαs
  responsiveness. Emphasis chosen for narrative clarity.
- **AC10 (sAC) excluded.** Soluble bicarbonate sensor, not part of the
  brain GPCR–cAMP integration story.
- **No explicit ligand — labeled "Dopamine (or other ligand)"** because
  the framework generalizes to any antagonistic-pair receptor system
  (adenosine, adrenergic) without changing the integration topology.

## Cross-references

- Receptor → Gα coupling network (Fig 2.1a): `Fig2_1/panel_a_network/`
- Antagonistic-pair populations and AC composition (Fig 2.7 a + b):
  `Fig2_7/panels/panel_ab_da_aden_joint/`
- Coupling consensus data: `data/neurotransmitter_couplings.xlsx`
- AC functional classification: Sadana & Dessauer 2009; Dessauer et al.
  2017 (*Pharm Rev*).
