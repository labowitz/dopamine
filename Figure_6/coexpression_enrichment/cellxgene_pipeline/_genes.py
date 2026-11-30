"""Genes pulled by the CellxGene re-extraction.

Single source of truth — imported by every step of the pipeline so the gene
list stays consistent between extraction, merge, and analysis.

Grouping
--------
DRD     5  dopamine receptors (DRD1-5)
ADCY   10  adenylyl cyclases (ADCY1-10; ADCY10 is the soluble form)
ADORA   4  adenosine receptors (ADORA1, ADORA2A, ADORA2B, ADORA3)
PDE4    4  cAMP-degrading phosphodiesterase 4 family (PDE4A-D)
GPROT   5  Galpha subunits — Gs/Golf, Gi family, Go (GNAS, GNAI1/2/3, GNAO1)

Total   28 genes.

If a gene symbol fails to resolve in a Census query, the extraction script
will log it and continue. Symbol→Ensembl resolution happens via Census
`feature_name`; aliases that have been renamed (rare for this list) would
need to be added explicitly.
"""

DRD     = ['DRD1', 'DRD2', 'DRD3', 'DRD4', 'DRD5']
ADCY    = [f'ADCY{i}' for i in range(1, 11)]                       # ADCY1..ADCY10
ADORA   = ['ADORA1', 'ADORA2A', 'ADORA2B', 'ADORA3']
PDE4    = ['PDE4A', 'PDE4B', 'PDE4C', 'PDE4D']
GPROT   = ['GNAS', 'GNAI1', 'GNAI2', 'GNAI3', 'GNAO1']

GENES = DRD + ADCY + ADORA + PDE4 + GPROT

GENE_GROUP = (
    {g: 'DRD'    for g in DRD} |
    {g: 'ADCY'   for g in ADCY} |
    {g: 'ADORA'  for g in ADORA} |
    {g: 'PDE4'   for g in PDE4} |
    {g: 'GPROT'  for g in GPROT}
)

# Useful positive control: ADORA2A and DRD2 co-detection in striatum (well-known
# biology; if the extraction reproduces it, the pipeline is trustworthy).
POSITIVE_CONTROL = ('ADORA2A', 'DRD2', 'striatum')

# Neuron classifier (matches the regex used in Fig 1 panels b/c/d/e and the
# coexpression scripts in the parent folder so pb_id matches downstream).
NEURON_PAT = (
    r'neuron|interneuron|gabaergic|glutamatergic|pyramidal|medium spiny|'
    r'granule cell|purkinje|stellate|unipolar brush|brush cell|cajal-retzius|'
    r'chandelier|dopaminergic|noradrenergic|intratelencephalic|extratelencephalic|'
    r'corticothalamic|near-projecting'
)
