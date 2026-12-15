"""Gap equations, the local vanishing at three equal positions,
and the remaining pruning tests in 09. Run with assertions enabled.
"""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import prod
import numpy as np
from sparse_rank import P, kernel, combine
from linear import kernel as rankmod
from arm_base import alt, template


@cache
def gh(r, s, mark=-1):
    # gaps as lists b (subtract 1 at marked).
    if r < 0 or r > (s + (mark >= 0)) * (s + 1 + (mark >= 0)) // 2:
        return ()

    def cols():
        for cuts in combinations(range(r + s), s):
            g = tuple(b - a - 1 for a, b in zip((-1,) + cuts, cuts + (r + s,)))
            V = {}
            for j, b in enumerate(g):
                for h in range(1, min(b, 2) + 1):
                    V[h, g[:j] + (b - h,) + g[j + 1 :]] = b - h + 1 + (j == mark)
            yield tuple(x + 1 + (mark >= 0 and mark <= i) for i, x in enumerate(cuts)), V

    return list(kernel(cols()))


@cache
def patterns(s, d):
    return [
        x for x in combinations_with_replacement(range(s + 1), d) if len(set(x) - {0}) == s
    ]


# D in differences with u=(x1+xm)/2 and v_i=x_{i+1}-x_i.
def basic(m, d, spider=True):
    for s in range(1, d + 1 + int(not spider)):
        if s >= m:
            continue
        r = m - 1 - s
        for V in gh(r, s):
            tags = [
                (i, X)
                for X in combinations_with_replacement(range(s + 1), d)
                for i in range(1, s + 1)
                if len(set(X + (i,)) - {0}) == s and (not spider or i in X)
            ]
            for j, x in tags:
                F = {}
                for z, c in V.items():
                    v = (0,) + z
                    F[v[j], tuple(v[a] for a in x)] = c
                yield F
        if spider:
            for j in range(s + 1):
                for V in gh(r - 1, s, j):
                    for x in patterns(s, d):
                        F = {}
                        for z, c in V.items():
                            v = (0,) + z + (m,)
                            xx = tuple(v[a] for a in x)
                            for i in range(v[j] + 1, v[j + 1]):
                                F[i, xx] = c
                        yield F


@cache
def revone(m, w):
    i, x = w
    f = Counter()
    # use u=(x1+xm)/2 instead, so reversal sign trivial
    f[i, x] += 1
    f[m - i, tuple(sorted((m - j if j else 0 for j in x)))] -= (-1) ** (
        1 + sum(j > 0 for j in x)
    )
    return f


def sym(m, w):
    i, x = w
    f = Counter({(-1, tuple(sorted(x + (i,)))): 1})
    f.update(revone(m, w))
    return f


def filt(B, f):
    def col(z):
        R = Counter()
        for w, d in z.items():
            for i, c in f(w).items():
                R[i] += c * d
        return R

    K = list(kernel((i, col(z)) for i, z in enumerate(B)))
    return [combine(B, g) for g in K]


def assignments(m):
    for mask in range(1 << (m - 3)):
        left = []
        right = []
        for i in range(m - 3):
            (left if mask & (1 << i) else right).append(i)
        yield left, right


def samples(m, steps=2):
    state = 9183

    def v():
        nonlocal state
        state = state * 48271 % 2147483647
        return 1 + state % (P - 1)

    for step in range(steps):
        for gap in range(m - 4, -1, -1):
            for j in range(0, gap // 2 + 1):
                h = m - gap
                for r in (1, 2):
                    if h < r + 2:
                        continue
                    vals = [v() for _ in range(h - r - 2)]
                    for _ in range(2):
                        yield gap, j, vals, [v() for i in range(r)], v()


def block_rows(m, steps=2):
    # The last three removals have a common parameter t.
    # The central surviving spine vertex has parameter y.
    # After the prefix assignments are fixed, the remaining tree
    # can have three leaves only if the marker is at that centre.
    forms = []
    for F in [template(m), alt(m)]:
        D = [[] for _ in range(m)]
        for (i, x), c in F.items():
            if 0 < i < m - 1:
                assert x[0] and x[-1]
                u = (x[0] - 1,) + x[1:-1] + (x[-1] - 1,)
                D[i].append((c, tuple(j for j, h in enumerate(u) for _ in range(h))))
        forms.append(D)
    for gap, j, vals, center, t in samples(m, steps):
        X = []
        W = []
        I = []
        residual = [[0] * 3 for _ in forms]
        for a, b in assignments(m - gap + 1 - len(center)):
            A = [vals[i] for i in a] + [t]
            B = [vals[i] for i in b] + [t]
            wt = prod(x - z for x, z in zip(A, A[1:])) * prod(x - z for x, z in zip(B, B[1:]))
            raw = wt
            for mid in (center, center[::-1]):
                for k0, y in enumerate(mid):
                    wt = raw if len(mid) == 1 else raw * (t - y)
                    p = A + mid + B[::-1]
                    wt = wt * p[0] * p[-1]
                    w = [wt, wt * (p[0] + p[-1]), wt * p[0] * p[-1]]
                    if gap > 0:
                        w[1] = wt * p[0] if not j else 0
                        w[2] = 0
                    q = [0] * j + p + [0] * (gap - j)
                    i = j + len(A) + k0
                    # These two integer tests show that subtracting the templates
                    # preserves every selected row, before any modular reduction.
                    for rr, D in zip(residual, forms):
                        value = sum(
                            c * q[a0] * q[a1] * q[a2] * q[a3] for c, (a0, a1, a2, a3) in D[i]
                        )
                        for k, u in enumerate(w):
                            rr[k] += value * u
                    X.append(
                        [(q[0] + q[-1]) * pow(2, -1, P) % P]
                        + [(x - z) % P for z, x in zip(q, q[1:])]
                    )
                    W.append([c % P for c in w])
                    I.append(i)
        assert all(not any(r) for r in residual)
        yield np.array(X, dtype=np.int64), np.array(W, dtype=np.int64).T, np.array(I)


def testK(m, K, steps=2, d=4):
    words = list(set(w for a in K for w in a))
    n = len(words)
    if not n:
        return K
    idx = {w: j for j, w in enumerate(words)}
    V = np.zeros((n, len(K)), dtype="int64")
    for i, a in enumerate(K):
        for w, y in a.items():
            V[idx[w], i] = y % P
    rows = []
    byj = []
    for j in range(1, m):
        J = [h for h, (i, x) in enumerate(words) if i == j]
        byj.append(
            (
                np.array(J, dtype=np.int64),
                np.array([words[h][1] for h in J], dtype=np.int64).reshape(len(J), d),
            )
        )
    for X, W, I in block_rows(m, steps):
        M = np.zeros((3, n), dtype=np.int64)
        for j, (J, E) in enumerate(byj, 1):
            S = np.where((I == j) | (I + 1 == j))[0]
            if not len(S) or not len(J):
                continue
            B = (W[:, S] * np.where(I[S] == j, 1, -1)) % P
            T = X[np.ix_(S, E[:, 0])]
            for a in range(1, d):
                T = (T * X[np.ix_(S, E[:, a])]) % P
            M[:, J] = B @ T % P
        rows.append(M)
    A = np.vstack(rows) @ V % P
    Z = rankmod(A)
    return [combine(K, {i: int(c) for i, c in enumerate(v) if c}) for v in Z.T]


def exercise(m):
    B = list(basic(m, 4))
    C = filt(B, lambda w: sym(m, w))
    D = testK(m, C) if C else []
    print(m, len(B), len(C), len(D), flush=True)
    assert len(D) == int(m in (9, 10))
    return D


if __name__ == "__main__":
    print("length  gap_space  after_shear_and_reversal  after_pruning")
    for m in range(9, 22):
        exercise(m)
    print("PASS")
