"""Cache the small plotted series of a figure script so the figure can be
rebuilt without the large raw inputs.

Two Supplementary figures (S05, S09) are computed from per-well arrays in the
revision data set, which is several gigabytes and is not part of this deposit.
What those scripts actually plot is a few dozen numbers. `cached` stores that
result as JSON beside the script, so:

  * with the raw arrays present, the function runs and the cache is refreshed;
  * without them, the cached numbers are loaded and the figure still builds.

The cached JSON is the same object the function returned, so the figure is
identical either way. Delete the cache file to force a recompute.

usage:
    from series_cache import cached

    @cached('drd1')
    def drd1():
        ...
"""
import functools
import json
import os

import numpy as np


def _plain(o):
    """Convert numpy scalars, arrays and tuples into JSON-native types."""
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return {'__ndarray__': o.tolist()}
    if isinstance(o, tuple):
        return {'__tuple__': [_plain(x) for x in o]}
    if isinstance(o, list):
        return [_plain(x) for x in o]
    if isinstance(o, dict):
        # JSON keys are always strings. Where a key is not a string, keep the
        # pairs as a list so the key's type survives the round trip; a cache
        # that silently turned int keys into str would change the figure.
        if all(isinstance(k, str) for k in o):
            return {k: _plain(v) for k, v in o.items()}
        return {'__items__': [[_plain(k), _plain(v)] for k, v in o.items()]}
    return o


def _revive(o):
    if isinstance(o, dict):
        if '__ndarray__' in o and len(o) == 1:
            return np.asarray(o['__ndarray__'])
        if '__tuple__' in o and len(o) == 1:
            return tuple(_revive(x) for x in o['__tuple__'])
        if '__items__' in o and len(o) == 1:
            return {_revive(k): _revive(v) for k, v in o['__items__']}
        return {k: _revive(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_revive(x) for x in o]
    return o


def cached(name, cache_dir=None):
    def wrap(fn):
        @functools.wraps(fn)
        def inner(*a, **kw):
            d = cache_dir or os.path.join(
                os.path.dirname(os.path.abspath(fn.__globals__['__file__'])), 'cache')
            p = os.path.join(d, f'{name}.json')
            def empty(x):
                # These producers signal "inputs absent" with None or with an
                # empty container, and an empty result must never be cached
                # over a good one.
                return x is None or (hasattr(x, '__len__') and len(x) == 0)

            why = None
            try:
                out = fn(*a, **kw)
                if empty(out):
                    why = 'inputs not found'
            except Exception as e:
                out, why = None, f'{type(e).__name__}: {e}'
            if empty(out):                         # inputs absent: use the cache
                if not os.path.exists(p):
                    raise SystemExit(
                        f'{name}: could not compute the series ({why}) and there is no '
                        f'cached copy at {p}.\nSee DATA.md for the revision data set.')
                print(f'  {name}: using cache/{name}.json ({why})')
                with open(p) as fh:
                    return _revive(json.load(fh))
            os.makedirs(d, exist_ok=True)          # inputs present: refresh the cache
            tmp = p + '.tmp'
            with open(tmp, 'w') as fh:
                json.dump(_plain(out), fh, indent=1, allow_nan=True)
            os.replace(tmp, p)
            return out
        return inner
    return wrap
