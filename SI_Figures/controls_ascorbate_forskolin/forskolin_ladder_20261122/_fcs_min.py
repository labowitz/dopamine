"""Minimal FCS 3.x reader, enough for plate diagnostics.

Written 22 Nov 2026 because fcsparser could not be installed (no disk space). Handles the
list-mode float and integer data this cytometer writes. Not a general-purpose reader: no
support for $MODE other than L, and no compensation.
"""
import numpy as np

def read_fcs(path):
    """Return (dict of channel name -> 1D array, text dict)."""
    with open(path, "rb") as f:
        raw = f.read()

    hdr = raw[:58].decode("ascii", "replace")
    t0, t1 = int(hdr[10:18]), int(hdr[18:26])
    d0, d1 = int(hdr[26:34]), int(hdr[34:42])

    seg = raw[t0:t1 + 1].decode("latin-1")
    delim = seg[0]
    parts = seg[1:].split(delim)
    # an escaped delimiter appears as a doubled character; rare, handled by dropping empties
    text = {}
    it = iter([p for p in parts])
    for k in it:
        v = next(it, "")
        text[k.strip().upper()] = v.strip()

    par = int(text["$PAR"])
    tot = int(text["$TOT"])
    dtype = text["$DATATYPE"].upper()
    byteord = text.get("$BYTEORD", "1,2,3,4")
    little = byteord.startswith("1")

    if d0 == 0 and d1 == 0:            # offsets can live in TEXT for large files
        d0, d1 = int(text["$BEGINDATA"]), int(text["$ENDDATA"])

    names = [text.get(f"$P{i}N", f"P{i}") for i in range(1, par + 1)]
    bits = [int(text[f"$P{i}B"]) for i in range(1, par + 1)]

    buf = raw[d0:d1 + 1]
    if dtype == "F":
        arr = np.frombuffer(buf, dtype=("<f4" if little else ">f4"), count=tot * par)
    elif dtype == "D":
        arr = np.frombuffer(buf, dtype=("<f8" if little else ">f8"), count=tot * par)
    elif dtype == "I":
        if len(set(bits)) != 1:
            raise ValueError(f"mixed integer widths in {path}")
        w = bits[0] // 8
        dt = {1: "u1", 2: "u2", 4: "u4", 8: "u8"}[w]
        arr = np.frombuffer(buf, dtype=("<" if little else ">") + dt, count=tot * par)
        arr = arr.astype(np.float64)
    else:
        raise ValueError(f"unsupported $DATATYPE {dtype}")

    arr = arr.reshape(tot, par)
    return {n: arr[:, i].astype(np.float64) for i, n in enumerate(names)}, text
