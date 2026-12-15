"""Small deterministic modular linear algebra for the path certificates.

Requires Python 3.10+ and NumPy. All matrix entries are integers.
The widest products here are far below signed 64-bit overflow.
"""
from functools import cache
import numpy as np

P = 1009
assert all(P % j for j in range(2, 32))


@cache
def powers(n, d):
    if n == 1:
        return ((d,),)
    return tuple((i,) + tail for i in range(d+1)
                 for tail in powers(n-1, d-i))


def mul(factors):
    result = 1
    for f in factors:
        result = result * (f % P) % P
    return result


def points(n, count):
    value = 9715
    rows = []
    for _ in range(count):
        row = []
        for _ in range(n):
            value = 48271 * value % 2147483647
            row.append(1 + value % (P-1))
        rows.append(row)
    return np.array(rows, dtype=np.int64).T


def kernel(M):
    """Reduced row elimination in blocks of up to 32 columns.

    The temporary array B selects original rows and pivot columns.
    C contains the normalized selected rows. These pivot rows then
    eliminate the whole block in the other rows of A at once.
    """
    A = np.asarray(M, dtype=np.int64, order='C') % P
    m, n = A.shape
    k, ids = 0, []
    for j in range(0, n, 32):
        if k == m:
            break
        B = A[k:, j:j+32].copy()
        piv = []
        for h in range(B.shape[1]):
            rows = np.flatnonzero(B[:, h])
            if not len(rows):
                continue
            i = int(rows[0])
            piv.append(i)
            ids.append(j+h)
            factors = B[:, h, None] * pow(int(B[i, h]), -1, P) % P
            B = (B - factors * B[i:i+1]) % P
        t = len(piv)
        if t == 0:
            continue
        cols = ids[-t:]
        C = A[k+np.array(piv), j:].copy()
        for row, col in enumerate(cols):
            b = col-j
            C[row] = C[row] * pow(int(C[row, b]), -1, P) % P
            factors = C[:, b, None].copy()
            factors[row] = 0
            C = (C - factors * C[row:row+1]) % P
        if k:
            A[:k, j:] = (A[:k, j:] - A[:k, cols] @ C) % P
        inside = set(piv)
        # Save unselected rows displaced by the new pivot rows.
        for old, new in zip((u for u in range(t) if u not in inside),
                            (u for u in piv if u >= t)):
            A[k+new, j:] = A[k+old, j:]
        A[k:k+t, j:] = C
        k += t
        if k < m:
            A[k:, j:] = (A[k:, j:] - A[k:, cols] @ C) % P
    used = set(ids)
    free = [j for j in range(n) if j not in used]
    result = np.zeros((n, len(free)), dtype=np.int64)
    result[free, :] = np.eye(len(free), dtype=np.int64)
    result[ids, :] = (-A[:k, free]) % P
    assert not np.any(A[k:])
    assert np.array_equal(A[:k, ids], np.eye(k, dtype=np.int64))
    assert not np.any((np.asarray(M, dtype=np.int64) % P) @ result % P)
    return result


def basis(A):
    """A basis for the column space, using the free-column indices."""
    K = kernel(A)
    # Each column of K has a 1 at its unique free index, and can
    # only have nonzero pivot entries at earlier indices.
    free = [np.flatnonzero(v)[-1] for v in K.T]
    return np.delete(A, free, axis=1)


def meet(A, B):
    if not A.size or not B.size:
        return np.empty((A.shape[0], 0), dtype=np.int64)
    coeff = kernel(np.column_stack((A, -B)))[:A.shape[1]]
    return basis(A @ coeff % P)
