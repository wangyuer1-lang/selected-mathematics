"""Sparse arithmetic for the proof checks. Only the Python standard library is used."""
from collections import Counter

P = 1009
assert all(P % d for d in range(2, 32))


def kernel(columns, mod=P):
    """Yield a basis of the nullspace of (column name, sparse column) pairs."""
    lookup = {}
    for w, col in columns:
        V = {w: 1}
        B = {v: c % mod for v, c in col.items() if c % mod}
        while B:
            i = max(B)
            v = B[i]
            if i not in lookup:
                s = pow(v, -1, mod)
                lookup[i] = ({u: c*s % mod for u, c in B.items()},
                             {u: c*s % mod for u, c in V.items()})
                break
            for Z, D in zip((B, V), lookup[i]):
                for u, c in D.items():
                    f = (Z.get(u, 0) - v*c) % mod
                    if f:
                        Z[u] = f
                    else:
                        Z.pop(u, None)
        else:
            yield V


def combine(basis, weights):
    """Combine sparse columns with prescribed coefficients."""
    out = Counter()
    for i, b in weights.items():
        for k, a in basis[i].items():
            out[k] += a*b
    return {k: a % P for k, a in out.items() if a % P}
