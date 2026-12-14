"""Minimal graph6 reader (no dependencies beyond numpy)."""
import numpy as np


def g6(path):
    s = open(path, 'rb').read().strip()
    if s[0] == 126:
        n = ((s[1] - 63) << 12) | ((s[2] - 63) << 6) | (s[3] - 63); body = s[4:]
    else:
        n = s[0] - 63; body = s[1:]
    bits = np.unpackbits(np.frombuffer(bytes(c - 63 for c in body), dtype=np.uint8)[:, None], axis=1)[:, 2:].ravel()
    A = np.zeros((n, n), dtype=np.int64)
    iu = [(i, j) for j in range(1, n) for i in range(j)]
    I = np.array(iu).T
    A[I[0], I[1]] = bits[:len(iu)]
    return A | A.T
