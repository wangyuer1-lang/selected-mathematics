"""The six-block lift, the long contraction, and the overlap at degree ten.

Run without -O. Arithmetic uses only integers. A power vector represents
a monomial, with an exponent for every path position, including zeros.
"""
from collections import Counter
from itertools import combinations, permutations
from math import comb
import numpy as np

from linear import P, mul, powers, points, kernel
from block_tests import bracket, vand, quotient, tests, monomials


def partial(x):
    """One possible lift of the prescribed five-position restrictions,
    before imposing the reversal and Lie equations. End factors omitted.
    """
    value = 0
    for i in range(5):
        short = np.delete(x, i+1, axis=0)
        value += mul([quotient(short)] +
                     [y for j, y in enumerate(np.diff(x, axis=0)) if i != j])
    return value % P


def lift():
    # A = partial + V*C, with C of degree three on six variables.
    exps = powers(6, 3)
    x = points(6, 86)
    def columns(z):
        return np.column_stack((monomials(z, exps)*vand(z)[:, None] % P,
                                partial(z)))
    symmetry = columns(x)-columns(x[::-1])
    lie = np.zeros((258, len(exps)+1), dtype=np.int64)
    for p, sign in bracket(tuple(range(6))):
        z = x[list(p)]
        G = sign*tests(mul((vand(z), z[0], z[-1])), z)
        lie += G[:, None]*np.tile(columns(z), (3, 1)) % P
    K = kernel(np.vstack((symmetry, lie)))
    assert K.shape == (57, 1) and K[-1, 0] == 1
    print('lift at six blocks: 57 columns including the scale, nullity 1')
    return dict(zip(exps, map(int, K[:-1, 0])))


def difference(n, i, j):
    def var(k):
        return tuple(int(r == k) for r in range(n))
    return {var(i): 1, var(j): -1}


def multiply(n, terms):
    R = {(0,)*n: 1}
    for poly in terms:
        Y = Counter()
        for u, a in R.items():
            for v, b in poly.items():
                Y[tuple(t+z for t, z in zip(u, v))] += a*b
        R = {k: y % P for k, y in Y.items() if y % P}
    return R


def five_quotient(n, order):
    a, b, c, d, e = order
    linear = Counter(difference(n, a, d))
    linear.update(difference(n, b, e))
    return [difference(n, c, a), difference(n, d, b),
            difference(n, e, c), linear]


def second(n, coeff=None):
    # Restore both end factors. This returns F, not F/(a*b).
    end = {tuple(int(i in (0, n-1)) for i in range(n)): 1}
    edges = [difference(n, j+1, j) for j in range(n-1)]
    if n == 5:
        return multiply(5, [end]+edges+five_quotient(5, range(5)))
    assert n == 6
    R = Counter(multiply(n, [end]+edges+[coeff]))
    for j in range(5):
        short = [k for k in range(6) if k != j+1]
        R.update(multiply(n, [end]+edges[:j]+edges[j+1:]+
                          five_quotient(6, short)))
    return {u: c % P for u, c in R.items() if c % P}


def alternating(n):
    T = Counter()
    for j in range(1, n-2):
        for p in permutations(range(1, 5)):
            w = [0]*n
            for r, i in zip((0, j, j+1, n-1), p):
                w[r] = i
            T[tuple(w)] += (-1)**sum(a > b for i, a in enumerate(p)
                                      for b in p[i+1:])
    return {w: c for w, c in T.items() if c}


def derivative(F, j, length):
    # Differentiate once at each extreme, then identify the positions.
    # A length of 1 denotes just one derivative.
    T = Counter()
    for w, c in F.items():
        d = w[j]
        if length > 1:
            d *= w[j+length-1]
        if not d:
            continue
        power = sum(w[j:j+length])-1-(length > 1)
        u = w[:j]+(power,)+w[j+length:]
        T[u] += c*d
    return T


def palette(F):
    masses, values = (1, 2, 3, 4, 5), (2, 3, 5, 7, 11)
    B = [[p*values[max(i, j)] for j, p in enumerate(masses)]
         for i in range(5)]
    leaf = list(map(sum, B))
    def dot(a, b):
        return sum(u*v for u, v in zip(a, b)) % P
    def tree(w):
        u = [pow(a, w[-1], P) for a in leaf]
        for d in reversed(w[:-1]):
            u = [pow(a, d, P)*dot(b, u) % P for a, b in zip(leaf, B)]
        return dot(masses, u)
    return sum(c*tree(w) for w, c in F.items()) % P


def contraction():
    M5 = second(5)
    M6 = second(6, lift())
    for j in range(5):
        reduced = Counter()
        for w, c in M6.items():
            reduced[w[:j]+(w[j]+w[j+1],)+w[j+2:]] += c
        assert {w: c % P for w, c in reduced.items() if c % P} == M5
    for n, T in [(5, M5), (6, M6)]:
        # With m-1 path vertices contracted the all-spine and the
        # one-leaf terms are zero for both shapes. These are the
        # two-leaf contributions from the four contracted positions.
        val = []
        for F in (alternating(n), T):
            R = Counter()
            for j in range(4):
                R.update(derivative(F, j, n-3))
            val.append(palette(R))
        print('contraction from', n, 'blocks: first, second =', *val)
        assert val == [0, 407]


def overlap(n):
    """Independent check of the double-star calculation for sample n."""
    out = Counter()
    for w, c in alternating(n).items():
        for a, b in ((2, 4), (4, 2)):
            if w[0] != a:
                continue
            if w[1] >= b:
                out[(w[1]-b,)+w[2:]] += c*comb(w[1], b)
            if w[1]+1 == b:
                out[w[2:]] += c
    k = (0,)*(n-4)
    assert {w: c for w, c in out.items() if c} == {
        (1,)+k+(4,): 1, (4,)+k+(1,): -1,
        (2,)+k+(3,): -1, (3,)+k+(2,): 1,
        (1, 1)+k+(2,): -3, (1, 2)+k+(1,): 3}


if __name__ == '__main__':
    contraction()
    for n in range(4, 17):
        overlap(n)
    print('overlap illustration, n=4 through 16: six terms each')
    print('PASS')
