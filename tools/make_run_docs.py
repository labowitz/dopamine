#!/usr/bin/env python3
"""Generate every per-folder RUN.md, and the figure table in README.md, from MANIFEST.csv.

One source of truth. Edit MANIFEST.csv, re-run this, and the per-folder
instructions and the README table cannot disagree with each other.

usage:
    python3 tools/make_run_docs.py            # show what would change
    python3 tools/make_run_docs.py --write    # write the files
"""
import csv
import os
import sys

WRITE = '--write' in sys.argv
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST = os.path.join(ROOT, 'MANIFEST.csv')

TIERS = {
    'none': 'Everything needed is in this folder. No download.',
    'processed': 'Reads processed tables that ship in the repository. No download.',
    'gated': 'Needs the gated per-cell arrays: `DataGated_npy/` at the repository root. '
             'See [DATA.md]({datamd}).',
    'raw': 'Needs the raw per-well arrays: `DataRaw_fcs_eflq_npy/` at the repository root. '
           'See [DATA.md]({datamd}).',
    'parquet': 'Needs `per_cell_DRD_ADCY_ADORA_PDE4_GPROT.parquet` at the repository root. '
               'See [DATA.md]({datamd}).',
    'census': 'Queries the CellxGene Census over the network. Needs `cellxgene-census` '
              'installed and will not run offline.',
}

TEMPLATE = """# {title}

{what}

## Run it

```bash
cd {folder}
{command}
```

{tier_note}

Writes: {outputs}

Typical run time: {runtime}
{extra}"""

def rows():
    with open(MANIFEST) as fh:
        return [r for r in csv.DictReader(fh) if r.get('folder')]

def render(r):
    # link depth must match the folder, otherwise the DATA.md link 404s
    depth = r['folder'].count('/') + 1
    datamd = '../' * depth + 'DATA.md'
    extra = ''
    if r.get('notes'):
        extra = '\n> **Note.** ' + r['notes'] + '\n'
    return TEMPLATE.format(
        title=r['title'],
        what=r['what'],
        folder=r['folder'],
        command=r['command'],
        tier_note=TIERS.get(r['data_tier'], r['data_tier']).format(datamd=datamd),
        outputs=r['outputs'] or 'see the script',
        runtime=r['runtime'] or 'not measured',
        extra=extra)

def main():
    if not os.path.exists(MANIFEST):
        sys.exit(f'not found: {MANIFEST}')
    n = 0
    for r in rows():
        d = os.path.join(ROOT, r['folder'])
        if not os.path.isdir(d):
            print(f'  MISSING FOLDER  {r["folder"]}')
            continue
        p = os.path.join(d, 'RUN.md')
        body = render(r)
        old = open(p).read() if os.path.exists(p) else None
        if old == body:
            print(f'  unchanged  {r["folder"]}/RUN.md')
            continue
        print(f'  {"write" if WRITE else "would write"}  {r["folder"]}/RUN.md')
        if WRITE:
            open(p, 'w').write(body)
        n += 1

    # the README table
    lines = ['| Item | Folder | Run | Data needed |', '|---|---|---|---|']
    for r in rows():
        lines.append(f'| {r["item"]} | `{r["folder"]}` | `{r["command"]}` | {r["data_tier"]} |')
    table = '\n'.join(lines)
    out = os.path.join(ROOT, 'tools', '_figure_table.md')
    if WRITE:
        open(out, 'w').write(table + '\n')
    print(f'\n  {"wrote" if WRITE else "would write"} tools/_figure_table.md '
          f'({len(rows())} rows) for pasting into README.md')
    print(f'  {n} RUN.md file(s) {"written" if WRITE else "to write"}')

if __name__ == '__main__':
    main()
