# Figure 4 — model selection

AICc comparison of the additive cooperative and composition models.

## Run it

```bash
cd Figure_4
python3 fig4_model_selection.py
```

Needs the gated per-cell arrays: `DataGated_npy/` at the repository root. See [DATA.md](../DATA.md).

Writes: PNG SVG and the model-comparison table

Typical run time: not measured

> **Note.** Reads the shared gating constants out of data_pipeline/generate_fig3_v3.py. Do not reformat that file: the slice is found by searching for its section markers.
