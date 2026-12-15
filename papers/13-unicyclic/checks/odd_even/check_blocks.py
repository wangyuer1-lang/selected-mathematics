"""Proof of the three short-degree path tests in 04. Run without -O.

The first letter in an ordered list is the outermost bracket.
For 2, 3, 4 or 5 blocks we may enumerate coefficients exactly.
For larger block counts it suffices to evaluate a single bracket
at a finite set of integer tuples. A zero kernel certifies full rank
in characteristic zero. Permuting the block names covers every path.
"""
from collections import Counter
from functools import cache
from itertools import permutations
from math import comb, prod

from sparse_rank import P, kernel


@cache
def powers(n, t):
    if n == 1:
        return [(t,)]
    return [(i,)+w for i in range(t+1) for w in powers(n-1, t-i)]


def lie(t):
    if len(t) == 1:
        return [(t, 1)]
    return [(p, a) for z, v in lie(t[1:])
            for p, a in (((t[0],)+z, v), (z+(t[0],), -v))]


def add(a, b):
    return tuple(i+j for i, j in zip(a, b))


def multiply(A, B):
    F = Counter()
    for x, c in A.items():
        for y, d in B.items():
            F[add(x, y)] += c*d
    return {x: c for x, c in F.items() if c}


@cache
def edge_product(n, p, e):
    # Polynomial on the labeled variables. Differences occur squared.
    def unit(i):
        return tuple(int(j == i) for j in range(n))
    F = {(0,)*n: 1}
    for i, j in zip(p, p[1:]):
        g = {unit(i): -1, unit(j): 1}
        F = multiply(F, multiply(g, g))
    G = {add(unit(p[0]), unit(p[-1])): 1}
    for _ in range(e):
        F = multiply(F, G)
    return F


def exact(n, t, exponents):
    by_path = {}
    for i, word in enumerate(permutations(range(n-1))):
        for p, c in lie(word+(n-1,)):
            # Reversal contributes a common factor of two.
            if p[0] < p[-1]:
                by_path.setdefault(p, []).append((i, c))
    for p, rows in by_path.items():
        for u in powers(n, t):
            col = {}
            for e in exponents:
                for y, d in edge_product(n, p, e).items():
                    x = add(u, y)
                    for i, c in rows:
                        col[e, i, x] = c*d
            yield (p, u), col


def sampled(n, t, exponents):
    paths = [(p, s) for p, s in lie(tuple(range(n))) if p[0] < p[-1]]
    size = len(paths)*comb(n-1+t, t)
    state = 9715
    rows = []
    for _ in range(size+8):
        x = []
        for j in range(n):
            state = (state*48271) % 2147483647
            x.append(1 + state % (P-1))
        rows.append(x)
    for p, sign in paths:
        base = [sign*prod((x[i]-x[j])**2 for i, j in zip(p, p[1:])) % P for x in rows]
        for u in powers(n, t):
            col = {}
            for row, (x, c) in enumerate(zip(rows, base)):
                f = c*prod(a**b for a, b in zip(x, u)) % P
                for e in exponents:
                    col[e, row] = f*(x[p[0]]*x[p[-1]])**e % P
            yield (p, u), col


def check(n, t, es, test):
    count = 0
    def cols():
        nonlocal count
        for item in test(n, t, es):
            count += 1
            yield item
    nullity = sum(1 for _ in kernel(cols()))
    print(n, t, ''.join(map(str, es)), test.__name__, count, nullity, flush=True)
    assert nullity == 0


if __name__ == '__main__':
    print('blocks  degree  endpoint_exponents  method  columns  nullity')
    # Cases with two and three blocks have a short direct proof as well.
    for d, es in [(5, (0, 1)), (5, (2,)), (6, (1, 2))]:
        for n in range(2, d+2):
            t = d+1-n
            check(n, t, es, exact if n <= 4 or t >= 2 else sampled)
    print('PASS')
