# Figure 7 — Neural-network-like architecture for neuromodulatory GPCR signal integration

Conceptual schematic: extracellular ligands → receptor / G-protein "hidden layer"
(weights = transcript abundance) → adenylyl cyclase non-linear integration layer
(AC isoforms as activation functions) → integrated cAMP output.

## Contents

```
Fig7_complete_CB.svg      the figure as it ships, colourblind-safe palette
Fig7_complete_CB.png      same, 3600 x 2405 px, rendered from the SVG
Fig7_canvas.afdesign      editable Affinity Designer source
panels/network_schematic/ panel components
```

`Fig7_complete_CB.png` is rendered directly from `Fig7_complete_CB.svg`; regenerate with

```bash
python3 -c "import cairosvg; cairosvg.svg2png(url='Fig7_complete_CB.svg', \
    write_to='Fig7_complete_CB.png', scale=3600/3448)"
```

The pre-revision
version and an intermediate recolouring pass are in
`_archive_2026-11-19/Figure_7_superseded/`:

```
Fig7_complete_PRE-CB.svg             the original palette, as in the preprint
Fig7_PRE-CB_from_Michael_folder.svg  byte-identical copy of the pre-CB version
```

Do not paste any of those into the manuscript.

## Status

Source recovered. The earlier "SOURCE FILE MISSING" note in this README is obsolete:
`Fig7_canvas.afdesign` is present and `Fig7_complete_CB.{svg,png}` are exported from it.
