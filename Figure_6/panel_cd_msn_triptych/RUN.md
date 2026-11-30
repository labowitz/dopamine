# Figure 6C, 6D and 6E — MSN signalling predictions

Single-receptor signalling, DRD1+DRD2 co-expression, and adenosine co-stimulation.

## Run it

```bash
cd Figure_6/panel_cd_msn_triptych
python3 triptych_combined.py
```

Reads processed tables that ship in the repository. No download.

Writes: triptych_combined.{png,svg,pdf}

Typical run time: under 1 min

> **Note.** This is the published panel: verified pixel-identical to the shipped PNG. triptych_combined_CB.py is a later colour-blind variant that was NOT used in the paper. In-panel labels were retyped during Affinity assembly, so they differ from the matplotlib legend text. Assembled figure: Figure_6/Fig6_complete.svg.
