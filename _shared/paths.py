"""Project path resolution for the Combinatorial-Signaling thesis tree.

Notebooks anywhere in the project should resolve their data paths through
this module rather than hard-coding relative `../../...` chains. This
isolates the path layout into ONE place: if the project moves or
directories are renamed, only this file needs updating.

Usage from a notebook:

    import sys
    from pathlib import Path

    # Walk up to project root and put _shared/ on sys.path
    cur = Path.cwd().resolve()
    for parent in [cur, *cur.parents]:
        if (parent / '.project_root').exists():
            sys.path.insert(0, str(parent / '_shared'))
            break

    import paths as P
    from paths import DATA_DIR, DATA_GATED_DIR, PARAMS_DIR
    df = pd.read_csv(DATA_DIR / 'gpcr_patterns_pseudobulk_FULL.csv')

    # Per-figure params (recommended pattern):
    drd1 = P.params_for_fig('2.5') / 'Fig2c_DRD1_params.json'
    fig2b = P.params_for_fig('2.4') / 'Fig2b_fitted_params.json'

The block above is verbose but robust: it works regardless of where the
notebook is opened from, as long as the notebook lives somewhere under
the project root (marked by the `.project_root` sentinel file).
"""
from pathlib import Path
import os
import sys

def find_project_root(start: Path | None = None) -> Path:
    """Walk up from `start` (default cwd) until a directory containing
    `.project_root` is found; raise if none."""
    cur = (start or Path.cwd()).resolve()
    for parent in [cur, *cur.parents]:
        if (parent / '.project_root').exists():
            return parent
    raise RuntimeError(
        "Could not locate project root. Ensure a `.project_root` sentinel "
        "exists at the top of the Thesis Writing tree, and that this script "
        "is being run from somewhere underneath it."
    )

# Resolve once on import.
PROJECT_ROOT: Path = find_project_root()

# Top-level shared resources.
SHARED_DIR: Path = PROJECT_ROOT / '_shared'
SRC_DIR: Path = SHARED_DIR / 'src'                            # custom Python modules
DATA_DIR: Path = PROJECT_ROOT / 'data'                        # bioinformatics CSVs

def _external_archive(name: str) -> Path:
    """Locate a separately distributed data archive.

    The gated and raw tiers are too large to ship with the code, so they are not
    inside the repository by default. Looked for at the repository root, which is
    where DATA.md tells readers to unpack them, then in the parent directories,
    which is where they sit in the authors' working tree. Falls back to the
    repository root so the path in any error message is the one a reader should
    create.
    """
    for candidate in (PROJECT_ROOT / name,
                      PROJECT_ROOT / 'data' / name,
                      *[p / name for p in PROJECT_ROOT.parents]):
        if candidate.exists():
            return candidate
    return PROJECT_ROOT / name

DATA_GATED_DIR: Path = _external_archive('DataGated_npy')     # gated single-cell .npy (analysis input)
DATA_RAW_DIR: Path = _external_archive('DataRaw_fcs_eflq_npy')  # raw FCS provenance (read-only)
PARAMS_DIR: Path = PROJECT_ROOT / 'params'                    # truly shared params
PIPELINE_DIR: Path = PROJECT_ROOT / 'pipeline'                # CellxGene pipeline
CONFIG_DIR: Path = PROJECT_ROOT / 'config'                    # HPC pipeline config
DOCS_DIR: Path = PROJECT_ROOT / 'docs'                        # project docs

# Per-figure folders. In this published deposit the figures use the paper's
# numbering (Figure_1 ... Figure_7), so the old thesis figure numbers used
# internally by some scripts (2.4 ... 2.7) are mapped to the corresponding
# paper-figure folders here:
#   thesis 2.4 (single-cell receptor + cAMP)   -> Figure_2
#   thesis 2.5 (combinatorial DRD1+DRD2)        -> Figure_4
#   thesis 2.6 (adenylyl cyclase knockdowns)    -> Figure_5
#   thesis 2.7 (pathway motif / AC composition) -> Figure_6
FIG_DIRS: dict[str, Path] = {
    '2.4': PROJECT_ROOT / 'Figure_2',
    '2.5': PROJECT_ROOT / 'Figure_4',
    '2.6': PROJECT_ROOT / 'Figure_5',
    '2.7': PROJECT_ROOT / 'Figure_6',
}

def fig_dir(fig: str) -> Path:
    """Return the per-figure folder for a thesis figure number, e.g. '2.5'."""
    if fig not in FIG_DIRS:
        raise KeyError(
            f"Unknown figure '{fig}'. Known figures: {sorted(FIG_DIRS.keys())}"
        )
    return FIG_DIRS[fig]

def params_for_fig(fig: str) -> Path:
    """Return the params/ subfolder for a thesis figure (e.g., '2.4', '2.5').

    Use for cross-figure parameter references, e.g. when Fig 2.5's DRD2
    consistency check needs to load the Fig 2.4 baseline.
    """
    return fig_dir(fig) / 'params'

def env_override(name: str, default: Path) -> Path:
    """Allow an environment variable to override a default path.

    Useful for HPC vs local machine: set DATA_GATED_DIR=/path/to/local
    in the shell to point notebooks at a different location without
    editing this file.
    """
    val = os.environ.get(name)
    return Path(val).resolve() if val else default

# Apply environment overrides for the heavy-data paths.
DATA_GATED_DIR = env_override('DATA_GATED_DIR', DATA_GATED_DIR)
DATA_RAW_DIR = env_override('DATA_RAW_DIR', DATA_RAW_DIR)
PARAMS_DIR = env_override('PARAMS_DIR', PARAMS_DIR)
DATA_DIR = env_override('DATA_DIR', DATA_DIR)

# Auto-extend sys.path so that `import figure_style`, `import dopamine_model`,
# etc. resolve regardless of where the notebook lives. This is the side
# effect that makes the one-line `import paths` pattern useful in notebooks.
def _ensure_on_syspath(p: Path) -> None:
    s = str(p)
    if p.is_dir() and s not in sys.path:
        sys.path.insert(0, s)

_ensure_on_syspath(SRC_DIR)        # full module set: figure_style, dopamine_model, three_ac_*, etc.
_ensure_on_syspath(SHARED_DIR)     # paths.py itself + the older figure_style at _shared/ root

# === Back-compat aliases (will be removed once all notebooks migrate) ===
# Older notebooks use `LEGACY_SRC_DIR`. Keep the alias pointing at the new location.
LEGACY_SRC_DIR: Path = SRC_DIR
