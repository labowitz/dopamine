#!/usr/bin/env python3
"""Re-run the analysis and check that it still reproduces the deposited figures.

Runs each item in MANIFEST.csv in a scratch copy of the repository, so your own
figures are never overwritten, then compares the regenerated parameter files and
images against CHECKSUMS.tsv.

usage:
    python3 tools/verify_reproduction.py                 # everything runnable
    python3 tools/verify_reproduction.py --tier none     # only items needing no download
    python3 tools/verify_reproduction.py --item "SI Fig 10"
    python3 tools/verify_reproduction.py --record        # rewrite CHECKSUMS.tsv

Exit status is 0 when every item that ran reproduced, 1 otherwise, so this can
be wired into CI.
"""
import argparse
import csv
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST = os.path.join(ROOT, 'MANIFEST.csv')
CHECKSUMS = os.path.join(ROOT, 'CHECKSUMS.tsv')
WATCH = ('.json', '.csv', '.png', '.svg')
SKIP_DIRS = {'__pycache__', '.git', '.ipynb_checkpoints', '_superseded', '_retired',
             'DataGated_npy', 'DataRaw_fcs_eflq_npy'}

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.image as _mpimg
    import numpy as _np
    IMAGES_COMPARABLE = True
except Exception:                                      # pragma: no cover
    IMAGES_COMPARABLE = False

def md5(path):
    """Content hash, ignoring embedded timestamps.

    matplotlib stamps a creation date into PNG and SVG output, so a byte hash of
    an image changes on every run even when the picture is pixel for pixel
    identical. PNGs are hashed on decoded pixels and SVGs on markup with the
    volatile parts removed. Everything else is hashed byte for byte.

    If the image stack is unavailable this returns None for images, and the
    caller skips them rather than reporting a difference that is not real.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == '.png':
        if not IMAGES_COMPARABLE:
            return None
        return hashlib.md5(
            _np.ascontiguousarray(_mpimg.imread(path)).tobytes()).hexdigest()
    if ext == '.svg':
        import re
        s = open(path, encoding='utf-8', errors='replace').read()
        s = re.sub(r'<metadata>.*?</metadata>', '', s, flags=re.S)
        s = re.sub(r'<!--.*?-->', '', s, flags=re.S)
        s = re.sub(r'\d{4}-\d{2}-\d{2}T[\d:.]+', '', s)
        s = re.sub(r'(id|xlink:href|clip-path)="[^"]*"', '', s)
        return hashlib.md5(s.encode()).hexdigest()
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()

def tracked(base):
    """Every output-like file under base, as paths relative to base."""
    for d, dirs, files in os.walk(base):
        dirs[:] = [x for x in dirs if x not in SKIP_DIRS]
        for f in files:
            if f.endswith(WATCH):
                p = os.path.join(d, f)
                yield os.path.relpath(p, base), p

def record():
    rows = sorted((rel, h) for rel, h in
                  ((r, md5(p)) for r, p in tracked(ROOT)) if h is not None)
    with open(CHECKSUMS, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['path', 'md5'])
        w.writerows(rows)
    print(f'recorded {len(rows)} files in CHECKSUMS.tsv')

def load_checksums():
    if not os.path.exists(CHECKSUMS):
        sys.exit('CHECKSUMS.tsv not found. Run with --record first.')
    with open(CHECKSUMS) as fh:
        return {r['path']: r['md5'] for r in csv.DictReader(fh, delimiter='\t')}

def items(args):
    with open(MANIFEST) as fh:
        for r in csv.DictReader(fh):
            if not r.get('folder'):
                continue
            if args.tier and r['data_tier'] != args.tier:
                continue
            if args.item and args.item.lower() not in r['item'].lower():
                continue
            yield r

def command_for(row, workdir):
    """A non-interactive command. 'jupyter lab X.ipynb' means execute X.ipynb."""
    cmd = row['command']
    if cmd.startswith('jupyter lab '):
        nb = cmd[len('jupyter lab '):].strip()
        return [sys.executable, '-c',
                'import nbformat,sys;from nbclient import NotebookClient;'
                f'nb=nbformat.read({nb!r},as_version=4);'
                'NotebookClient(nb,timeout=1800,allow_errors=False).execute()']
    return cmd.split()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tier')
    ap.add_argument('--item')
    ap.add_argument('--record', action='store_true')
    ap.add_argument('--keep', action='store_true', help='keep the scratch copy')
    args = ap.parse_args()

    if args.record:
        return record()

    expected = load_checksums()
    if not IMAGES_COMPARABLE:
        print('note: matplotlib unavailable, so PNG comparison is skipped.\n'
              '      Numeric outputs are still checked.\n')
    scratch = tempfile.mkdtemp(prefix='verify_repro_')
    work = os.path.join(scratch, 'repo')
    print(f'scratch copy: {work}\n')
    # The data tiers and the 280 MB parquet are linked in below, never copied:
    # copying them duplicated ~24 GB into the scratch directory on every run.
    shutil.copytree(ROOT, work, symlinks=True,
                    ignore=shutil.ignore_patterns(
                        '__pycache__', '*.pyc', '.git', '_retired',
                        'DataGated_npy', 'DataRaw_fcs_eflq_npy', '*.parquet',
                        '*.zip', '*.afdesign', '*.h5ad'))
    # the external tiers stay where they are, linked in so nothing is duplicated
    for tier in ('DataGated_npy', 'DataRaw_fcs_eflq_npy'):
        for cand in (os.path.join(ROOT, tier),
                     os.path.join(os.path.dirname(ROOT), tier),
                     os.path.join(os.path.dirname(os.path.dirname(ROOT)), tier)):
            if os.path.isdir(cand):
                dst = os.path.join(work, tier)
                if not os.path.exists(dst):
                    os.symlink(cand, dst)
                break

    ran = ok = failed = drifted = 0
    problems = []
    for row in items(args):
        d = os.path.join(work, row['folder'])
        if not os.path.isdir(d):
            print(f'  SKIP      {row["item"]}: folder missing')
            continue
        # Remove the outputs this item is expected to regenerate, so a stale
        # file left in place cannot be mistaken for a successful reproduction.
        for _rel, _p in list(tracked(d)):
            try:
                os.remove(_p)
            except OSError:
                pass
        r = subprocess.run(command_for(row, d), cwd=d,
                           capture_output=True, text=True)
        ran += 1
        if r.returncode != 0:
            tail = (r.stderr or r.stdout).strip().splitlines()
            print(f'  FAIL      {row["item"]}: {tail[-1][:100] if tail else "no output"}')
            failed += 1
            problems.append(row['item'])
            continue
        # Numeric outputs must match. Images are reported but not failed on:
        # the scripts save with bbox_inches='tight' and ask for Arial, so the
        # raster dimensions depend on which fonts the machine has. A figure can
        # be scientifically identical and a different number of pixels wide.
        bad, pic = [], []
        for rel, p in tracked(d):
            key = os.path.relpath(p, work)
            got = md5(p)
            if got is None or key not in expected or got == expected[key]:
                continue
            (pic if p.endswith(('.png', '.svg')) else bad).append(rel)
        if bad:
            print(f'  CHANGED   {row["item"]}: {", ".join(sorted(bad)[:3])}'
                  + (f' and {len(bad) - 3} more' if len(bad) > 3 else ''))
            drifted += 1
            problems.append(row['item'])
        else:
            note = f'   (figure bytes differ, fonts: {len(pic)} file(s))' if pic else ''
            print(f'  ok        {row["item"]}{note}')
            ok += 1

    print(f'\n  {ok} reproduced, {drifted} changed, {failed} failed, of {ran} run')
    print('  "reproduced" means every numeric output matched exactly.')
    if not args.keep:
        shutil.rmtree(scratch, ignore_errors=True)
    else:
        print(f'  scratch kept at {work}')
    if problems:
        print('  look at: ' + ', '.join(problems))
    return 1 if problems else 0

if __name__ == '__main__':
    sys.exit(main())
