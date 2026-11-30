"""Read the internal field of an OpenFOAM volume field file, ascii or binary (64-bit scalars, little-endian).

Returns None for a uniform internal field, a 1-D array for scalars and an (n, ncomp) array otherwise.
"""
import re

import numpy as np

NCOMP = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9, "sphericalTensor": 1}


def read_field(path):
    raw = open(path, "rb").read()
    i = raw.find(b"internalField")
    seg = raw[i:]
    if re.match(rb"internalField\s+uniform", seg):
        return None
    m = re.search(rb"nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\(", seg)
    kind, n, start = m.group(1).decode(), int(m.group(2)), m.end()
    ncomp = NCOMP[kind]
    if re.search(rb"format\s+binary", raw[:i]):
        arr = np.frombuffer(seg[start:start + 8 * n * ncomp], dtype="<f8").copy()
        return arr if ncomp == 1 else arr.reshape(n, ncomp)
    if ncomp == 1:
        body = seg[start:start + 40 * n].decode()
        return np.array(body.split(None, n)[:n], float)
    end = seg.find(b"\n)", start)
    rows = re.findall(r"\(([^()]+)\)", seg[start:end].decode())
    return np.array([list(map(float, r.split())) for r in rows])
