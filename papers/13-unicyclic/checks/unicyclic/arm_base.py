"""Exact small joint spaces and their projections for 09.

Types 0, 1 and 2 represent the arm vector U, the auxiliary path A
and the pure path F. Positions are numbered from 0. The rank bound
uses modular elimination. The resulting short integer vectors are
verified again over the integers by recursive leaf removal.
"""

from collections import Counter
from functools import cache
from itertools import permutations, combinations, product
from math import gcd, prod
import numpy as np
from linear import P, powers as deg, points as tests, kernel as rankmod
from sparse_rank import kernel, combine


def inc(X, i):
    return X[:i] + (X[i] + 1,) + X[i + 1 :]


def ab(X):
    return (X[0] + 1,) + X[1:-1] + (X[-1] + 1,)


def both(m, t, k, join):
    if t:
        for w in deg(m + 1, k - 4 + t):
            if w <= w[::-1]:
                yield t, -1, ab(w)
    else:
        for i in range((m + 1) // 2):
            for x in deg(m, k - 4):
                if (i, x) <= (m - 1 - i, x[::-1]):
                    yield 0, i, ab(x)
        if not join:
            for x in deg(m - 1, k - 3):
                yield 0, 0, (0,) + inc(x, m - 2)


def revw(w):
    t, i, x = w
    return t, len(x) - 1 - i if i >= 0 else -1, x[::-1]


def symword(w):
    yield w
    if w != revw(w):
        yield revw(w)


def merged(x, j, h):
    return x[:j] + (sum(x[j : j + h]),) + x[j + h :]


# The marker is absorbed exactly when the merged block contains
# the pendant vertex. Its weight contributes one at the new position.
def compcol(z, w, h, fac=1):
    # maps to actual coordinates of a reversal symmetric relation. retain canonical words only.
    t, i, x = w
    l = len(x)
    for j in range(l + 1 - h):
        I = i if i < j else max(j, i - h + 1)
        a = t, I, merged(x, j, h)
        if a <= revw(a):
            z[h, a] += fac
    if not t and h >= 3:  # h=2 is zero by shear
        for j in range(max(0, i - h + 2), min(i, l - h + 1) + 1):
            v = inc(merged(x, j, h - 1), j)
            if v <= v[::-1]:
                z[h, (1, -1, v)] += fac


def init(m, k, join, R, incset=(1, 2, 0), maxh=3, debug=False):
    H = range(2, min(maxh, m - 1) + 1)

    def cols():
        for h in H:
            for j, rr in enumerate(R[m - h + 1]):
                yield (h, j), {(h, w): v for w, v in rr.items()}
        for t in incset:
            for w in both(m, t, k, join):
                z = Counter()
                for v in symword(w):
                    if not t:
                        _, i, x = v
                        z[12, (-1, -1, inc(x, i))] += 1
                        if join:
                            z[10, (-1, -1, x)] += 1
                    for h in H:
                        compcol(z, v, h)
                yield (-1, w), z

    C = [{w: b for (n, w), b in z.items() if n < 0} for z in kernel(cols())]
    if debug:
        print("initial", m, k, join, len(C), sum(len(z) for z in C), flush=True)
    return C


def assign(n, X):
    # X in shape (n, sample count)
    for mask in range(1 << (n - 1)):
        a = []
        b = []
        for i in range(n - 1):
            (a if mask & (1 << i) else b).append(i)
        p = a + [n - 1] + b[::-1]
        val = 1
        for i, j in zip(p, p[1:]):
            val = val * (X[min(i, j)] - X[max(i, j)]) % P
        yield p, val


def mon(X, E):
    T = X[E[:, 0], :]
    for j in range(1, E.shape[1]):
        T = T * X[E[:, j], :] % P
    return T


def make(m, C, K):
    # build sample matrix in coefficient coordinates

    n = m + 1
    V = {i: {} for i in range(-2, m)}
    for j, g in enumerate(C):
        for w, b in g.items():
            for t, i, x in symword(w):
                y = tuple(r for r, a in enumerate(x) for _ in range(a))
                V[i if not t else -t].setdefault(y, {})[j] = b
    E = {i: np.array(list(D), dtype=np.int64) for i, D in V.items() if D}
    mat = {}
    for i, H in V.items():
        if not H:
            continue
        M = np.zeros((len(H), len(C)), dtype=np.int64)
        for j, J in enumerate(H.values()):
            for r, v in J.items():
                M[j, r] = v
        mat[i] = M
    if not E:
        return np.zeros((0, len(C)), dtype=np.int64)

    def rows(X):
        N = X.shape[1]
        storage = {i: np.zeros((3 * N, len(f)), dtype=np.int64) for i, f in E.items()}

        def add(i, Y, D):
            G = D % P
            if i not in E or not G.any():
                return
            T = mon(Y, E[i]).T
            factors = [G, G * (Y[0] + Y[-1]) % P, G * Y[0] * Y[-1] % P]
            for l, h in enumerate(factors):
                storage[i][l * N : l * N + N] += h[:, None] * T % P

        for p, c in assign(n, X):
            Y = X[p]
            add(-1, Y, c)
            add(-2, Y, c)
        # Remove the marked pendant at slot j. Its neighbour must
        # survive longer, except if the pendant itself survives to the end.
        for j in range(n):
            other = list(range(j)) + list(range(j + 1, n))
            for p, c in assign(m, X[other]):
                P0 = [other[l] for l in p]
                Y = X[P0]
                for i, l in enumerate(P0):
                    if l > j:
                        b = X[j] - X[l]
                    elif j == m and l == m - 1:
                        b = X[l] - X[j]
                    else:
                        continue
                    add(i, Y, c * b * X[j])
        B = np.zeros((4 * N, len(C)), dtype=np.int64)
        for i, M in storage.items():
            u = N if i == -2 else 0
            B[u : u + 3 * N] += M % P @ mat[i]
        return B % P

    return rows(tests(n, K))


def expanded(z):
    return {v: c for w, c in z.items() for v in symword(w)}


def shrink(d):
    return {w: (v + P // 2) % P - P // 2 for w, v in d.items() if v % P}


def pick(z, t=0):
    return {(i, x): v for (u, i, x), v in z.items() if t == u}


def sub(x, y, t=1):
    V = Counter(x)
    for r, w in y.items():
        V[r] -= t * w
    return shrink(V)


def first(V):
    if not V:
        return {}
    c = V[min(V)]
    return shrink({k: y * pow(c, -1, P) for k, y in V.items()})


def ind(Z):
    B = {}
    for X in Z:
        z = shrink(X)
        while z:
            j = min(z)
            if j in B:
                z = sub(z, B[j], z[j])
            else:
                B[j] = first(z)
                break
    return B


# Exact verification. An endpoint marker extends the weighted path.
def canonical(i, x):
    if i == -1:
        return -1, min(x, x[::-1])
    if i == 0:
        return canonical(-1, (1,) + x)
    if i == len(x) - 1:
        return canonical(-1, x + (1,))
    return min((i, x), (len(x) - 1 - i, x[::-1]))


def process(B):
    C = Counter()
    for (i, x), c in B.items():
        if not c:
            continue
        if i == -1 and len(x) == 1:
            assert not c
        for rev in (False, True):
            k = len(x) - 1 - i if i != -1 and rev else i
            y = x[::-1] if rev else x
            a = y[0]
            z = y[1:]
            I = k - 1 if k != -1 else -1
            C[a + 1, canonical(I, z)] += c
            C[a, canonical(I, inc(z, 0))] -= c
        if i != -1:
            C[2, canonical(-1, x)] += c
            C[1, canonical(-1, inc(x, i))] -= c
    return C


def clean(B):
    v = [(w, c) for w, c in B.items() if c]
    if not v:
        return ()
    v.sort()
    f = gcd(*(c for w, c in v)) * (1 if v[0][1] > 0 else -1)
    return tuple((w, c // f) for w, c in v)


@cache
def check(V):
    if not V:
        return True
    if V[0][0][0] == -1 and len(V[0][0][1]) == 1:
        return False
    C = process(dict(V))
    for a in set(b for b, w in C):
        T = {w: c for (b, w), c in C.items() if a == b and c}
        if not check(clean(T)):
            return False
    return True


def split(z):
    W = [Counter() for _ in range(4)]
    for (t, i, x), c in z.items():
        for a in [0, 1]:
            for b in [0, 1]:
                X = x
                if a:
                    X = inc(X, 0)
                if b:
                    X = inc(X, len(X) - 1)
                W[int(t == 2) + a + b][canonical(i, X)] += c
    return W


def verify(z):
    M = Counter()
    for (t, i, x), c in z.items():
        if t == 0:
            M[inc(x, i)] += c
        assert z[revw((t, i, x))] == c
    if any(M.values()):
        return False
    return all(check(clean(B)) for B in split(z))


def alt(m, e=3):
    T = Counter()
    for i in range(1, m - 2):
        for a in permutations((0, 1, 2, e)):
            w = [0] * m
            l = (0, i, i + 1, m - 1)
            for r, x in zip(l, a):
                w[r] = x
            T[l[a.index(0)], tuple(w)] += (-1) ** sum(
                p > q for j, p in enumerate(a) for q in a[j + 1 :]
            )
    return T


# Template D, with v_0 = x_1 and positive indices for differences.
# Rows are the index of w, the four v indices, and the coefficient.
TABLE = [
    (1, 0, 2, 2, 3, -1),
    (1, 0, 2, 3, 3, -1),
    (1, 0, 2, 3, 4, -2),
    (1, 1, 2, 2, 3, -1),
    (1, 1, 2, 3, 3, -1),
    (1, 1, 2, 3, 4, -2),
    (1, 2, 2, 2, 3, -1),
    (1, 2, 2, 3, 3, -1),
    (1, 2, 2, 3, 4, -2),
    (1, 2, 3, 3, 4, -2),
    (1, 2, 3, 4, 4, -2),
    (1, 2, 3, 4, 5, -4),
    (2, 0, 1, 1, 3, 1),
    (2, 0, 1, 2, 3, 2),
    (2, 0, 1, 3, 3, 1),
    (2, 0, 1, 3, 4, 2),
    (2, 1, 1, 1, 3, 1),
    (2, 1, 1, 2, 3, 2),
    (2, 1, 1, 3, 3, 1),
    (2, 1, 1, 3, 4, 2),
    (2, 1, 2, 2, 3, 1),
    (2, 1, 2, 3, 3, 1),
    (2, 1, 2, 3, 4, 2),
    (3, 0, 1, 1, 2, -1),
    (3, 0, 1, 2, 2, -1),
    (3, 0, 1, 2, 4, 2),
    (3, 1, 1, 1, 2, -1),
    (3, 1, 1, 2, 2, -1),
    (3, 1, 1, 2, 4, 2),
    (3, 1, 2, 2, 4, 2),
    (3, 1, 2, 3, 4, 4),
    (3, 1, 2, 4, 4, 2),
    (3, 1, 2, 4, 5, 4),
    (4, 0, 1, 2, 3, -2),
    (4, 1, 1, 2, 3, -2),
    (4, 1, 2, 2, 3, -2),
    (4, 1, 2, 3, 3, -2),
    (4, 1, 2, 3, 5, 4),
    (5, 1, 2, 3, 4, -4),
]


def template(m):
    T = {(r, tuple(xs)): c for r, *xs, c in TABLE}
    return expandD(m, expandT(T, m))


def expandT(T, m):
    B = {}
    for (j, x), c in T.items():
        n = max(x + (j,))
        for idx in combinations(range(1, m), n):
            q = (0,) + idx
            B[q[j], tuple(q[h] for h in x)] = c
    return B


def expandD(m, C):
    B = Counter()
    for (j, x), c in C.items():
        for u in product(*([(h, 1), (h - 1, -1)] if h else [(0, 1)] for h in x)):
            d = [0] * m
            for h, b in u:
                d[h] += 1
            v = prod(b for h, b in u) * c
            w = ab(tuple(d))
            B[j, w] += v
            B[j - 1, w] -= v
    return {w: c for w, c in B.items() if c}


def basis8(m, R):
    C = init(m, 8, False, R)
    M = make(m, C, len(C) // 2 + 12)
    K = rankmod(M)
    B = [combine(C, {j: int(v) for j, v in enumerate(w) if v}) for w in K.T]
    # Triangular change of basis on the full, uncompressed coefficients
    # and choice of the least absolute representatives.
    L = list(ind(expanded(z) for z in B).values())
    assert len(L) == len(B)
    assert all(verify(z) for z in L)
    assert len(L) == (1 if m < 4 else 4)
    if m < 4:
        assert all(not pick(z) for z in L)
    else:
        V = [template(m), alt(m)]
        for z in L:
            D = pick(z)
            # The two supports have distinct witness entries. Test containment
            # over Z, by solving two scalar equations and checking every entry.
            J = next(i for i in V[1] if i not in V[0])
            I = next(i for i in V[0] if i not in V[1])
            d, e = V[0][I], V[1][J]
            assert all(
                d * e * D.get(w, 0)
                == e * D.get(I, 0) * V[0].get(w, 0) + d * D.get(J, 0) * V[1].get(w, 0)
                for w in set(D) | set(V[0]) | set(V[1])
            )
    print(m, len(C), len(B), sum(len(z) for z in L), flush=True)
    return B


def elementary():
    # Check reversal, the two sums on D, the shear on the alternating
    # template, and the nonzero four-position Lie functional.
    assert len(TABLE) == 39
    for m in range(2, 7):
        for j, D in enumerate((template(m), alt(m))):
            S = Counter()
            T = Counter()
            H = Counter()
            for (i, x), c in D.items():
                assert D[m - 1 - i, x[::-1]] == c
                S[x] += c
                T[inc(x, i)] += c
                H[canonical(i, x)] += c
            if j == 0:
                assert not any(S.values())
            assert not any(T.values())
            if m == 4:
                assert check(clean(H)) == bool(j)
    print("two templates: elementary identities verified")


def short():
    elementary()
    print("positions prefiltered kernel entries_in_exact_basis")
    R = {}
    for m in range(2, 9):
        R[m] = basis8(m, R)
    return R


if __name__ == "__main__":
    short()
    print("PASS")
