"""Degree nine joint systems, short lengths and the contraction identities.
All input vectors are witnesses. Membership is checked by exact leaf removal.
For the upper bound use only shear, two contractions and evaluated Lie tests.
"""

from collections import Counter
from functools import cache
from itertools import chain
from math import gcd
from pathlib import Path
import numpy as np
from arm_base import P, assign, both, compcol, inc, ind, merged, pick, revw, symword, verify
from linear import kernel, points


@cache
def data():
    R = {m: [] for m in range(2, 11)}
    path = Path(__file__).with_name("joint_vectors.txt")
    for line in path.read_text(encoding="ascii").splitlines():
        n, j, t, i, v, c = line.split()
        n, j, t, i, c = map(int, (n, j, t, i, c))
        x = tuple(map(int, v))
        assert t in (0, 1, 2)
        assert len(x) == n + (t != 0) and sum(x) == 7 + t and c
        assert 0 <= i < n if t == 0 else i == -1
        assert (x[0] or i == 0) and (x[-1] or i == n - 1)
        if j == len(R[n]):
            R[n].append({})
        for w in symword((t, i, x)):
            assert w not in R[n][j]
            R[n][j][w] = c
    return R


def columns(m):
    for t in (1, 2, 0):
        for w in both(m, t, 9, False):
            z = Counter()
            for v in symword(w):
                if not t:
                    _, i, x = v
                    z[12, (-1, -1, inc(x, i))] += 1
                for h in range(2, min(3, m - 1) + 1):
                    compcol(z, v, h)
            yield w, z
    for h in range(2, min(3, m - 1) + 1):
        for j, rr in enumerate(data()[m - h + 1]):
            yield (-h, j, ()), {(h, w): v for w, v in rr.items() if w <= revw(w)}


from heapq import heapify, heappop, heappush


def tables(cols):
    R = {}
    keys = []
    for w, D in cols:
        j = len(keys)
        keys.append(w)
        for u, v in D.items():
            if v % P:
                R.setdefault(u, {})[j] = v % P
    return keys, list(R.values())


def sparse(rows, n, threshold=128):
    # smallest column, pivot in smallest row
    V = [set() for j in range(n)]
    for i, row in enumerate(rows):
        for j in row:
            V[j].add(i)
    Q = [(len(A), j) for j, A in enumerate(V) if A]
    heapify(Q)
    piv = []
    while Q:
        d, j = heappop(Q)
        if d != len(V[j]):
            continue
        i = min(V[j], key=lambda u: (len(rows[u]), u))
        row = rows[i]
        if d >= threshold and len(row) >= threshold:
            break
        inv = pow(-row[j], -1, P)
        targets = list(V[j] - {i})
        for q in row:
            V[q].remove(i)
        Y = {q: c * inv % P for q, c in row.items() if q != j}
        piv.append((j, Y))
        rows[i] = {}
        for r in targets:
            B = rows[r]
            c = B.pop(j)
            for q, a in Y.items():
                v = (B.get(q, 0) + c * a) % P
                if v:
                    if q not in B:
                        V[q].add(r)
                    B[q] = v
                else:
                    del B[q]
                    V[q].remove(r)
        V[j].clear()
        for q in Y:
            if V[q]:
                heappush(Q, (len(V[q]), q))
    return piv


def prefilter(m):
    keys, rows = tables(columns(m))
    piv = sparse(rows, len(keys))
    used = {j for j, _ in piv}
    keep = [j for j in range(len(keys)) if j not in used]
    M = np.array([[r.get(j, 0) for j in keep] for r in rows if r], dtype="int64").reshape(
        (-1, len(keep))
    )
    W = kernel(M)
    Z = np.zeros((len(keys), W.shape[1]), dtype="int64")
    Z[keep] = W
    for j, d in reversed(piv):
        if d:
            Z[j] = np.array(list(d.values()), dtype="int64") @ Z[list(d)] % P
    # The extra lower-space coordinates occur last. Verify every relation.
    for B in tables(columns(m))[1]:
        assert not np.any(np.array(list(B.values()), dtype="int64") @ Z[list(B)] % P)
    n = sum(k[0] >= 0 for k in keys)
    return keys[:n], Z[:n]


def values(Y, E):
    # Each product of at most 6 reduced factors fits in signed int64.
    T = Y[E[:, 0], :]
    for j in range(1, E.shape[1]):
        if j == 6:
            T = T % P
        T = T * Y[E[:, j], :]
    return T.T % P


def rows(m, keys, Z, N):
    n = m + 1
    X = points(n, N)
    index = {w: j for j, v in enumerate(keys) for w in symword(v)}
    classes = {}
    for w, j in index.items():
        t, i, x = w
        h = i if not t else -t
        classes.setdefault(h, []).append((x, j))
    E = {}
    accum = {}
    idx = {}
    for i, L in classes.items():
        L.sort()
        E[i] = np.array(
            [tuple(k for k, y in enumerate(x) for _ in range(y)) for x, j in L], dtype="int64"
        )
        idx[i] = [j for x, j in L]
        accum[i] = np.zeros((3 * N, len(L)), dtype="int64")

    def add(i, Y, g, T=None):
        if i not in E:
            return
        g = g % P
        if T is None:
            T = values(Y, E[i])
        factors = (g, g * (Y[0] + Y[-1]) % P, g * Y[0] * Y[-1] % P)
        for j, h in enumerate(factors):
            accum[i][j * N : j * N + N] += h[:, None] * T

    # Reversal gives the same rows, so use half the assignments on each spine.
    for p, c in assign(n, X):
        if p[0] < p[-1]:
            Y = X[p]
            add(-1, Y, c)
            add(-2, Y, c)
    if m > 2:
        for j in range(2, m - 1):
            assert np.array_equal(E[1], E[j])
    for j in range(n):
        other = [h for h in range(n) if h != j]
        for p, c in assign(m, X[other]):
            if p[0] > p[-1]:
                continue
            P0 = [other[t] for t in p]
            Y = X[P0]
            T = None
            for i, h in enumerate(P0):
                if h > j:
                    b = X[j] - X[h]
                elif j == m and h == m - 1:
                    b = X[h] - X[j]
                else:
                    continue
                if 0 < i < m - 1:
                    if T is None:
                        T = values(Y, E[i])
                    add(i, Y, c * b * X[j], T)
                else:
                    add(i, Y, c * b * X[j])
    R = np.zeros((4 * N, Z.shape[1]), dtype="int64")
    for i, M in accum.items():
        start = N if i == -2 else 0
        # Integer dot products, including the lower-space change of basis.
        R[start : start + 3 * N] += np.einsum(
            "ij,kj->ik", M % P, np.ascontiguousarray(Z[idx[i]].T)
        )
    return R % P


def short(m):
    W, Z = prefilter(m)
    N = Z.shape[1] // 4 + 48
    M = rows(m, W, Z, N)
    K = kernel(M)
    print("short", m, len(W), Z.shape[1], N, K.shape[1], flush=True)
    assert K.shape[1] == len(data()[m])


def combine_vertex(z, h):
    V = Counter()
    for (i, x), c in z.items():
        for j in range(len(x) - h):
            V[i if i < j else max(j, i - h), merged(x, j, h + 1)] += c
    return {w: c for w, c in V.items() if c}


def down(z, h):
    for _ in range(h):
        z = combine_vertex(z, 1)
    return z


def lin(x, a, y, b):
    return {
        w: x.get(w, 0) * a + y.get(w, 0) * b
        for w in x.keys() | y.keys()
        if x.get(w, 0) * a + y.get(w, 0) * b
    }


def rankQ(V):
    B = {}
    for z in V:
        while z:
            j = min(z)
            if j not in B:
                B[j] = z
                break
            b = B[j]
            z = lin(z, b[j], b, -z[j])
            if z:
                d = gcd(*z.values())
                if d > 1:
                    z = {w: c // d for w, c in z.items()}
    return len(B)


def action():
    for t, d, c, dim in [(0, 10, 1, 3), (2, 7, 0, 4)]:
        B = [down(pick(z, t), 1) for z in data()[7]]
        assert rankQ(B) == d
        V = []
        W = []
        for m in range(8, 11):
            a = m - c
            for z in data()[m]:
                T = pick(z, t)
                J = down(T, m - 6)
                K = down(combine_vertex(T, 2), m - 8)
                Y = lin(K, a * (a - 1), J, 1 - a)
                V.append(Y)
                W.append(lin(J, 1, Y, -1))
        assert rankQ(B + V + W) == d and rankQ(V) == dim and rankQ(W) == d - dim
        print("type, total, two summands", t, d, rankQ(V), rankQ(W))


def exact():
    print("m  dimension  U  F  rank_after_L1_to_six  exact_entries")
    for m, L in data().items():
        assert all(verify(z) for z in L)
        assert len(ind(L)) == len(L)
        V = [[pick(z, t) for z in L] for t in (0, 2)]
        d, e = [rankQ(B) for B in V]
        assert d + e == len(L) + int(m == 6)
        J = sum(rankQ([down(z, m - 6) for z in B]) for B in V) if m >= 7 else "-"
        if m >= 7:
            assert J == len(L) == 17
        print(m, len(L), d, e, J, sum(len(z) for z in L), flush=True)
    action()


if __name__ == "__main__":
    exact()
    for n in range(2, 9):
        short(n)
    print("PASS")
