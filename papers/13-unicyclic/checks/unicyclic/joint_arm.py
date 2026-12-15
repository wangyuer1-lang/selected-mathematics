"""The small-block tests with one arm. See 10_Unicyclic for the
restriction and merger formulas. All matrices are over F_1009.
"""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
import numpy as np
from arm_base import assign, ind, merged, shrink
from arm_gaps import filt, gh, patterns, revone, sym
from joint_profiles import conv, gap1, parts, rr, sigma
from block_tests import bracket, monomials, vand, tests, points, mul, powers
from sparse_rank import kernel, combine
from linear import P, kernel as rankmod


def pow5(X, k):
    if not k:
        return np.ones((X.shape[1], 1), dtype=np.int64)
    return monomials(X, powers(X.shape[0], k))


@cache
def structure(s):
    r = s - 2
    width = len(powers(s, 7 - s))
    N = (2 ** (s - 2) * width) // 2 + 16
    X = points(s, N)
    # free length-s A columns
    M = pow5(X, 7 - s)
    G = []
    for p, c in assign(s, X):
        if p[0] > p[-1]:
            continue
        z = X[p]
        Y = tests(mul([c, z[0], z[-1], vand(z)]), z)
        G.append(Y[:, None] * np.tile(M, (3, 1)) % P)
    M = np.column_stack(G)
    # find left annihilator
    Q = rankmod(M.T).T
    print("struct", s, M.shape, Q.shape, flush=True)
    return X, Q


def lrows(K, r):
    s = r + 2
    X, Q = structure(s)
    N = X.shape[1]
    # build lookup at each set of r occupied boundaries
    lookup = {}
    for j, Z in enumerate(K):
        for (i, x), c in Z.items():
            if len(set(x) - {0}) != r:
                continue
            h = tuple(sorted(set(x) - {0}))
            e = (x.count(0),) + tuple(x.count(b) - 1 for b in h)
            V = lookup.setdefault((i, h), {})
            V.setdefault(e, {})[j] = c
    T = {}
    for w, g in lookup.items():
        V = powers(r + 1, 5 - r)
        A = np.zeros((len(V), len(K)), dtype="int64")
        for e, B in g.items():
            t = V.index(e)
            for j, c in B.items():
                A[t, j] = c
        T[w] = A

    @cache
    def get(j, k, pos):
        H = T.get((j, pos), 0) - T.get((k, pos), 0)
        return None if np.isscalar(H) or not H.any() else H

    # index i=1..m D_i=E_{i-1}-E_i
    def evalD(x, H):
        V = np.vstack([((x[0] + x[-1]) * pow(2, -1, P) % P)[None, :], np.diff(x, axis=0) % P])
        return (pow5(V, 5 - r) @ H) % P * vand(x)[:, None] % P

    def ptseq(ell):
        a = 0
        b = []
        for c in ell[:-1]:
            a += c
            b.append(a)
        return tuple(b)

    def process(tup):
        R = np.zeros((3 * N, len(K)), dtype="int64")

        def add(c, z, D):
            R[:] += tests(mul([c, z[0], z[-1]]), z)[:, None] * np.tile(D, (3, 1)) % P

        for p, c in assign(s, X):
            q = [tup[j] for j in p]
            z = X[p]
            for j in range(s - 1):
                if min(q[j], q[j + 1]) >= 2:
                    continue
                L = q[:j] + [q[j] + q[j + 1] - 1] + q[j + 2 :]
                end = sum(q[: j + 1])
                H = get(end - 1, end, ptseq(L))
                if H is None:
                    continue
                t = np.vstack((z[: j + 1], z[j + 2 :] + (z[j] - z[j + 1])[None, :])) % P
                add(-c * z[j] % P, z, evalD(t, H))
        for j, bj in enumerate(tup):
            if bj > 1:
                continue
            others = [a for a in range(s) if a != j]
            for p, c in assign(s - 1, X[others]):
                pp = [others[h] for h in p]
                L = [tup[h] for h in pp]
                z = X[pp]
                pos = ptseq(L)
                bounds = (0,) + pos + (sum(L),)
                for a, l in enumerate(pp):
                    if l > j:
                        d = X[j] - X[l]
                    elif j == s - 1 and l == s - 2:
                        d = X[l] - X[j]
                    else:
                        continue
                    H = get(bounds[a], bounds[a + 1], pos)
                    if H is None:
                        continue
                    add(mul([c, d, X[j]]), z, evalD(z, H))
        return (Q @ (R % P)) % P

    return process


def test(m, K, r):
    assert K and all(len(set(w[1]) - {0}) == r for z in K for w in z)
    dt = lrows(K, r)
    V = np.eye(len(K), dtype="int64")
    for j, l in enumerate(parts(m + 1, r + 2)):
        if min(l) > 1:
            continue
        Y = dt(l)
        H = rankmod(Y @ V % P)
        V = V @ H % P
        if V.shape[1] == 0:
            break
    print(
        "test", m, r, len(K), "survivors", V.shape[1], "through composition", j + 1, flush=True
    )
    return [combine(K, {i: int(c) for i, c in enumerate(v) if c}) for v in V.T]


def part(m, s, d=5, both=True):
    r = m - 1 - s
    gen = gh if both else gap1
    for V in gen(r, s):
        tags = [
            (i, X)
            for X in combinations_with_replacement(range(s + 1), d)
            for i in range(1, s + 1)
            if len(set(X) - {0}) == s and i in X
        ]
        for j, x in tags:
            F = {}
            for z, c in V.items():
                v = (0,) + z
                F[v[j], tuple(v[a] for a in x)] = c
            yield F
    for j in range(s + 1):
        for V in gen(r - 1, s, j):
            for x in patterns(s, d):
                F = {}
                for z, c in V.items():
                    v = (0,) + z + (m,)
                    xx = tuple(v[a] for a in x)
                    for i in range(v[j] + 1, v[j + 1]):
                        F[i, xx] = c
                yield F


def partspace(m, s, both=True):
    V = list(part(m, s, both=both))

    def skim(w):
        i, x = w
        return sym(m, w) if i in x else revone(m, w)

    K = filt(V, skim)
    print("partial", m, s, both, len(V), len(K), flush=True)
    return K


def masked(z, n, h):
    T = Counter()
    for (i, X), v in z.items():
        for b in range(n - h):
            if any(b < j <= b + h for j in (i,) + X):
                continue
            T[i - h if i > b else i, tuple(j - h if j > b else j for j in X)] += v
    return shrink(T)


def subsp(V, fn):
    return [combine(V, z) for z in kernel((i, fn(v)) for i, v in enumerate(V))]


def sv(z, r):
    return {w: c for w, c in z.items() if len(set(w[1]) - {0}) == r}


@cache
def lower(n):

    V = subsp(rr(n), sigma)
    R = []
    for z in V:
        B = Counter()
        triple = Counter()
        for (i, w), c in z.items():
            assert w[0] and w[-1]
            if 0 < i < n - 1:
                triple[i, merged(w, i - 1, 3)] += c
            x = (w[0] - 1,) + w[1:-1] + (w[-1] - 1,)
            for j in range(1, i + 1):
                B[j, x] += c
        assert not any(y % P for y in triple.values())
        G = {}
        for j in range(1, n):
            F = conv({(-1, X): c for (i, X), c in B.items() if i == j}, n, "D", 3)
            for x, c in F.items():
                G[j, x] = c
        R.append(G)
    assert len(ind(R)) == len(R) == 7
    print(
        "short", n, "sum-zero dimension and rank through three occupied x differences", len(R)
    )
    return R


def filtH(m, s, K):

    for h in (2,):
        if not K:
            break
        L = lower(m - h)
        for r in range(1, s):
            L = subsp(L, lambda z: sv(z, r))
        H = list(ind(sv(z, s) for z in L).values())
        P1 = H + [masked(z, m, h) for z in K]
        K = [
            combine(K, {j - len(H): c for j, c in v.items() if j >= len(H)})
            for v in kernel(enumerate(P1))
        ]
        print("h", h, len(H), len(K), flush=True)
    return K


def seven():
    """Seven blocks, arbitrary merger coefficients. The position order
    for each reversal pair is the one with first label smaller than last.
    """
    X = points(7, 116)
    cols = []
    for p, c in bracket(tuple(range(7))):
        if p[0] > p[-1]:
            continue
        z = X[list(p)]
        v = np.diff(z, axis=0)
        G = mul([c, z[0], z[-1], *v])
        cols.append(tests(mul([G, *v]), z))
        for j in range(6):
            cols.append(tests(mul([G, z[j]] + [a for k, a in enumerate(v) if j != k]), z))
    A = np.column_stack(cols)
    Z = rankmod(A)
    assert A.shape == (348, 224) and Z.shape == (224, 0)
    print("seven blocks with merger terms", A.shape, "kernel", Z.shape[1], flush=True)


if __name__ == "__main__":
    seven()
    for m in (9, 10):
        lower(m - 2)
        for s in range(1, 4):
            K = partspace(m, s, False)
            assert not filtH(m, s, test(m, K, s))
    for s, lo, hi in [(3, 11, 15), (4, 9, 21)]:
        for m in range(lo, hi + 1):
            K = partspace(m, s, True)
            assert not K or not test(m, K, s)
    print("PASS")
