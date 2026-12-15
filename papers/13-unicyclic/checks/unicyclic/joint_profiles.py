"""Vanishing of the two scalar polynomials for a relation killed by L1,
in the two exceptional lengths, and shared difference-coordinate code.
"""

from collections import Counter
from functools import cache
from itertools import combinations
import numpy as np
from linear import P, kernel as rankmod, powers, points, mul
from arm_base import assign, ind, shrink, pick
from sparse_rank import kernel, combine
from block_tests import monomials, tests
from joint_base import data


def rr(m, t=0):
    return list(ind(pick(z, t) for z in data()[m]).values())


def sigma(z):
    T = Counter()
    for (i, x), c in z.items():
        T[-1, x] += c
    return shrink(T)


def parts(n, r):
    for x in combinations(range(1, n), r - 1):
        yield tuple(b - a for a, b in zip((0,) + x, x + (n,)))


def gap1(r, s, mark=-1):
    # weights b+1+delta(mark)
    def cols():
        for cuts in combinations(range(r + s), s):
            g = tuple(b - a - 1 for a, b in zip((-1,) + cuts, cuts + (r + s,)))
            V = {}
            for j, b in enumerate(g):
                if b:
                    V[g[:j] + (b - 1,) + g[j + 1 :]] = b + (j == mark)
            yield tuple(x + 1 + (mark >= 0 and mark <= i) for i, x in enumerate(cuts)), V

    return list(kernel(cols()))


def pureprim(n, s, d=7):
    TT = gap1(n - 1 - s, s)
    for v in TT:
        for e in powers(s + 1, d - s):
            x = tuple(i for i, k in enumerate(e) for _ in range(k + (i > 0)))
            w = Counter()
            for p, c in v.items():
                z = (0,) + p
                h = tuple(z[i] for i in x)
                w[h] += c
                w[tuple(sorted(n - i if i else 0 for i in h))] += c * (-1) ** (
                    len(h) - h.count(0)
                )
            yield shrink(w)


def uniq(B):
    L = []
    for v in B:
        if v:
            L.append(v)
    b = list(kernel(enumerate(L)))
    N = set(max(z) for z in b)
    return [z for i, z in enumerate(L) if i not in N]


def unW(W, n, d):
    Z = {}
    for j, w in enumerate(W):
        for x, c in w.items():
            if x not in Z:
                Z[x] = np.zeros(len(W), dtype="int64")
            Z[x][j] = c % P
    return Z


def block(n, d, tup, c):
    s = len(tup)
    pos = [0]
    for h in tup[:-1]:
        pos.append(pos[-1] + h)
    keys = powers(s, d)
    return [tuple(q for q, b in zip(pos, e) for i in range(b)) for e in keys]


def vX(z):
    return np.vstack([((z[0] + z[-1]) * pow(2, -1, P) % P)[None, :], np.diff(z, axis=0) % P])


def pT(n, d, s, kind, W, NN=36):
    T = unW(W, n, d)

    def mat(tup):
        keys = block(n, d, tup, 0)
        V = np.zeros((len(keys), len(W)), dtype="int64")
        for j, k in enumerate(keys):
            if k in T:
                V[j] = T[k]
        return V

    X = points(s, NN)
    H = np.eye(len(W), dtype="int64")
    Y = []
    for p, c in assign(s, X):
        if p[0] > p[-1]:
            continue
        z = X[p]
        G = monomials(vX(z), powers(s, d))
        if kind == "F":
            Y.append((p, (mul([c, z[0] ** 2, z[-1] ** 2]))[:, None] * G % P))
        else:
            Y.append((p, tests(c, z)[:, None] * np.tile(G, (3, 1)) % P))
    for k, e in enumerate(parts(n, s)):
        if not H.size:
            break
        R = sum(a @ mat(tuple(e[i] for i in p)) for p, a in Y) % P
        H = H @ rankmod(R @ H % P) % P
    return H


def under(w, n, h):
    F = Counter()
    for x, c in w.items():
        for i in range(n - h):
            if any(i < j <= i + h for j in x):
                continue
            F[tuple(j if j <= i else j - h for j in x)] += c
    return shrink(F)


def conv(z, n, kind, s=3):
    # return difference expansion via substitution on blocks plus inclusion. sparse through s
    T = {}
    g = {}
    for (i, x), c in z.items():
        if kind == "F":
            x = (x[0] - 1,) + x[1:-1] + (x[-1] - 1,)
        g[x] = g.get(x, 0) + c
    g = shrink(g)
    for l in range(s + 1):
        for Q in combinations(range(1, n), l):
            bound = (0,) + Q + (n,)
            W = Counter()
            for u, c in g.items():
                V = tuple(sum(u[i:j]) for i, j in zip(bound, bound[1:]))
                W[V] += c
            for U, b in shrink(W).items():
                for x, c in expv(U).items():
                    T[tuple(i for i, h in zip(bound, x) for _ in range(h))] = (
                        T.get(tuple(i for i, h in zip(bound, x) for _ in range(h)), 0) + c * b
                    )
    return shrink(T)


@cache
def expv(U):
    n = len(U)
    F = Counter({(0,) * n: 1})
    for i, h in enumerate(U):
        for a in range(h):
            T = Counter()
            for x, c in F.items():
                for j in range(n):
                    T[x[:j] + (x[j] + 1,) + x[j + 1 :]] += c * (
                        1 if not j else pow(2, -1, P) * (1 if j <= i else -1)
                    )
            F = shrink(T)
    return {x: c for x, c in F.items() if all(x[1:])}


def lo(m, kind, s=3):
    n = m + int(kind == "F")
    V = rr(m, 2 if kind == "F" else 0)
    if kind == "S":
        V = list(ind(sigma(z) for z in V).values())
    return [conv(z, n, kind, s) for z in V]


def filter_V(n, W, L, s):
    L = [{x: c for x, c in z.items() if len(set(x) - {0}) <= s} for z in L]
    V = [under(z, n, 2) for z in W]
    K = list(kernel(enumerate(L + V)))
    return [
        combine(W, {i - len(L): c for i, c in z.items() if i >= len(L)})
        for z in K
        if max(z) >= len(L)
    ]


def prim2(m, kind):
    n = m + int(kind == "F")
    W = []
    L = lo(m - 2, kind, 4)
    print("L", m, kind, len(L), flush=True)
    for s in range(1, 5):
        T = uniq(pureprim(n, s))
        Z = W + T
        if s <= 4:
            Z = filter_V(n, Z, L, s)
        H = pT(n, 7, s + 1, kind, Z, NN=28) if Z else np.array([[]])
        print(kind, n, s, "width", len(T), "filter", len(Z), "out", H.shape[1], flush=True)
        W = [combine(Z, {j: int(c) for j, c in enumerate(w) if c}) for w in H.T]
        if s >= 3 and not W:
            break
    return W


if __name__ == "__main__":
    for k in ("S", "F"):
        for m in (9, 10):
            assert not prim2(m, k)
    print("PASS")
