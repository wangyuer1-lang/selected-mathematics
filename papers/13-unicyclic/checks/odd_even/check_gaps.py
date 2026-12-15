"""Proof of the one-arm separation in 04 for lengths 11 through 15.

The degree bound applied before reduction is in characteristic zero.
In the allowed coefficient spaces, full rank of a matrix modulo 1009
certifies full column rank over Q. The row operations below use only
the first two contraction lengths for the gap equations.
"""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product

from sparse_rank import kernel


@cache
def gap_kernel(r, s):
    """s occupied differences, r omitted differences, s+1 gaps."""
    def columns():
        for cuts in combinations(range(r+s), s):
            g = tuple(j-i-1 for i, j in zip((-1,)+cuts, cuts+(r+s,)))
            row = Counter()
            for j, b in enumerate(g):
                for h in range(1, min(2, b)+1):
                    # A compressed string of h zeros has b-h+1 placements.
                    row[h, g[:j]+(b-h,)+g[j+1:]] += b-h+1
            yield cuts, row
    return list(kernel(columns()))


def basis(m):
    # 0 denotes x_1. Positive entries are successive differences.
    # The marker is a y difference, so its index must be positive.
    for s in range(1, 5):
        r = m-1-s
        if r < 0 or r > s*(s+1)//2:
            continue
        for z in gap_kernel(r, s):
            for j in range(s):
                for x in combinations_with_replacement(range(s+1), 3):
                    if len(set(x+(j+1,))-{0}) != s:
                        continue
                    B = {}
                    for u, c in z.items():
                        v = (0,)+tuple(i+1 for i in u)
                        B[v[j+1], tuple(v[b] for b in x)] = c
                    yield B


def extra_row(m, w):
    i, x = w
    F = Counter()
    # Replace the y difference by the corresponding x difference.
    F[0, 0, 0, tuple(sorted(x+(i,)))] += 1
    # Subtract the reversal. The initial x becomes the sum of the
    # initial x and all differences, and differences reverse with sign.
    F[1, i, 0, x] += 1
    terms = [tuple(range(m)) if j == 0 else (m-j,) for j in x]
    for y in product(*terms):
        F[1, m-i, 0, tuple(sorted(y))] -= (-1)**(1+sum(j > 0 for j in x))
    # Collapse the pendant vertex together with L old spine positions.
    # Select just the unweighted spider with arms 1, r, L-1-r.
    for L in range(3, m+1):
        for r in range(1, (L-1)//2+1):
            for k in set((r, L-1-r)):
                for j, sign in ((i-k, 1), (i-1-k, -1)):
                    if j < 0 or j > m-L:
                        continue
                    if any(j < a < j+L for a in x):
                        continue
                    y = tuple(a if a <= j else a-L+1 for a in x)
                    # Multiply by the common value at the merged block.
                    for a in range(j+1):
                        F[2, L, r, tuple(sorted(y+(a,)))] += sign
    return F


def extra(m, B):
    F = Counter()
    for w, c in B.items():
        for k, b in extra_row(m, w).items():
            F[k] += b*c
    return F


def check(m):
    A = list(basis(m))
    K = list(kernel((k, extra(m, B)) for k, B in enumerate(A)))
    print(m, len(A), len(K), flush=True)
    assert not K


if __name__ == '__main__':
    print("spine  after_gaps  after_shear_reversal_spiders")
    for size in range(11, 16):
        check(size)
    print("PASS")
