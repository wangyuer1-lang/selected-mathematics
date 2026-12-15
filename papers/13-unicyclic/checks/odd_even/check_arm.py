"""Proof of the one-arm separation in 04, for spine lengths 2 through 10.

Each column is the sum of a monomial and its reversal, even for a
palindromic monomial. Index -1 denotes the pure path with one extra
vertex. An index >= 0 is the attachment site of the marked leaf.
"""
from collections import Counter
from itertools import combinations_with_replacement

from sparse_rank import P, combine, kernel


def reflect(m, w):
    i, x = w
    last = m-1+(i < 0)
    return (last-i if i >= 0 else -1, tuple(last-j for j in reversed(x)))


def columns(m):
    for i in range(m):
        for x in combinations_with_replacement(range(m), 3):
            w = (i, x)
            if w <= reflect(m, w):
                yield w
    for x in combinations_with_replacement(range(m+1), 4):
        w = (-1, x)
        if w <= reflect(m, w):
            yield w


def collapse(a, j, length):
    return a if a < j else max(j, a-length+1)


def compress(m, w):
    """The two sum identities and every contraction of h vertices.
    Use the shape functional that is one on every unweighted tree.
    """
    C = Counter()
    for i, x in (w, reflect(m, w)):
        if i >= 0:
            C[0, False, -2, x] += 1
            C[0, False, -1, tuple(sorted(x+(i,)))] += 1
        for h in range(2, m+1):
            if i >= 0:
                # The block does not contain the marked leaf.
                for j in range(m-h+1):
                    y = tuple(collapse(a, j, h) for a in x)
                    C[-h, True, collapse(i, j, h), y] += 1
                # Marked leaf and h-1 spine vertices collapse to one point.
                for j in range(max(0, i-h+2), min(i, m-h+1)+1):
                    y = tuple(sorted((j,)+tuple(collapse(a, j, h-1) for a in x)))
                    C[-h, False, -1, y] += 1
            else:
                for j in range(m+2-h):
                    y = tuple(collapse(a, j, h) for a in x)
                    C[-h, False, -1, y] += 1
    return C


def assignments(t):
    """Enumerate the two-end removal orders of a path, with edge factors."""
    n = len(t)
    for mask in range(1 << (n-1)):
        a, b = [], []
        for j in range(n-1):
            (a if mask & (1 << j) else b).append(j)
        p = a+[n-1]+b[::-1]
        c = 1
        for u, v in zip(p, p[1:]):
            c = c*(t[min(u, v)]-t[max(u, v)]) % P
            if not c:
                break
        if c:
            yield p, c


def leaf_orders(m, t):
    # t encodes successive removals. The last vertex survives.
    for p, c in assignments(t):
        yield -1, tuple(t[i] for i in p), c
    for slot in range(m+1):
        other = list(range(slot))+list(range(slot+1, m+1))
        for p, c in assignments(t[:slot]+t[slot+1:]):
            z = tuple(t[other[j]] for j in p)
            for i, j in enumerate(p):
                if other[j] > slot:
                    f = t[slot]-z[i]
                elif slot == m and j == m-1:
                    f = z[i]-t[slot]
                else:
                    continue
                w = c*t[slot]*f % P
                if w:
                    yield i, z, w


def evaluated(m, t, words):
    """Three rows, with factors ab, ab(a+b), (ab)^2 respectively."""
    B = [Counter() for _ in range(3)]
    needed = {i: set() for i in range(-1, m)}
    for w in words:
        for i, u in (w, reflect(m, w)):
            needed[i].add(u)
    for i, z, c in leaf_orders(m, t):
        q = z[0]*z[-1] % P
        a = c*q % P
        b = a*(z[0]+z[-1]) % P
        d = a*q % P
        for u in needed[i]:
            if i == -1:
                j, k, l, h = u
                y = z[j]*z[k]*z[l]*z[h] % P
            else:
                j, k, l = u
                y = z[j]*z[k]*z[l] % P
            B[0][i, u] += a*y
            B[1][i, u] += b*y
            B[2][i, u] += d*y
    return [{w: (V[w]+V[reflect(m, w)]) % P for w in words} for V in B]


def tests(m):
    # A reproducible finite list of integer substitutions. Repetitions
    # accelerate the computation by forcing opposite-end removals.
    state = 6187+m

    def draw():
        nonlocal state
        state = state*48271 % 2147483647
        return state

    for z in range(50):
        t = [1+draw() % (P-1) for _ in range(m+1)]
        if z % 3 != 2:
            for i in range(z % 3, m-1, 2):
                if draw() % 3:
                    t[i+1] = t[i]
        yield tuple(t)


def check(m):
    words = list(columns(m))
    K = list(kernel((w, compress(m, w)) for w in reversed(words)))
    dim = len(K)
    steps = 0
    for t in tests(m):
        if not K:
            break
        steps += 1
        W = set(w for y in K for w in y)
        T = evaluated(m, t, W)

        def test(y):
            return {k: sum(c*B[w] for w, c in y.items()) for k, B in enumerate(T)}

        R = list(kernel((h, test(y)) for h, y in enumerate(K)))
        K = [combine(K, f) for f in R]
    print(m, len(words), dim, steps, len(K), flush=True)
    assert not K


if __name__ == '__main__':
    print("spine  columns  after_contraction  tuples  final_nullity")
    for size in range(2, 11):
        check(size)
    print("PASS")
