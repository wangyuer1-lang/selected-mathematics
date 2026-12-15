"""Wrap-up for 09. Start from scratch, including short and gap calculations.
This file takes longer to run than arm_tags.py.
"""

from collections import Counter
from itertools import combinations, permutations
from arm_base import (
    P,
    ab,
    alt,
    both,
    combine,
    compcol,
    deg,
    expanded,
    expandD,
    ind,
    kernel,
    make,
    pick,
    rankmod,
    revw,
    short,
    symword,
    template,
    verify,
)
from arm_gaps import exercise


def parts(n, r):
    for v in combinations(range(1, n), r - 1):
        yield tuple(j - i for i, j in zip((0,) + v, v + (n,)))


def unordered(n, r):
    return sorted(set(tuple(sorted(z)) for z in parts(n, r)))


def lengths(n, r):
    def cols():
        for h in range(1, n - r + 1):
            if r == 3:
                if n - h > 9:
                    continue
                for j in range(2):
                    yield (
                        (h, j),
                        {(h, g): 1 if not j else g.count(1) for g in unordered(n - h, r)},
                    )
        for x in unordered(n, r):
            G = Counter()
            for h in range(1, n - r + 1):
                if r == 3 and n - h > 9:
                    continue
                for g in unordered(n - h, r):
                    for j, z in enumerate(g):
                        if tuple(sorted(g[:j] + (z + h,) + g[j + 1 :])) == x:
                            G[h, g] += z
            yield (0, x), G

    V = list(kernel(cols()))
    S = ind({x: v for (i, x), v in w.items() if not i} for w in V)
    print("length profiles", n, r, len(unordered(n, r)), len(S))
    assert len(S) == (2 if r == 3 else 0)


def profile(V, N):
    T = {}
    for i, j in combinations(range(1, N), 2):
        h = i, j - i, N - j
        d = sum(a for (_, x), a in pick(V, 2).items() if sum(x[:i]) == 3 and sum(x[j:]) == 3)
        if h.count(1) in T:
            assert T[h.count(1)] == d
        T[h.count(1)] = d
    if len(T) == 3:
        assert T[0] + T[2] == 2 * T[1]
    return T


def pattern(x):
    return tuple(a for i, a in enumerate(x) if a or i == 0 or x[i - 1])


def extend(B, m):
    # Make candidate polynomials by collapsing runs of zeros. The resulting
    # joint identities are checked from scratch over the integers.
    D = {}
    for t in (1, 2):
        H = {}
        for n in (6, 7, 8):
            for w in deg(n + 1, 4 + t):
                x = ab(w)
                key = pattern(x)
                value = B[n].get((t, -1, x), 0)
                if key in H:
                    assert H[key] == value
                H[key] = value
        for w in deg(m + 1, 4 + t):
            x = ab(w)
            value = H.get(pattern(x), 0)
            if value:
                D[t, -1, x] = value
    return D


def extra(m, L):
    T = {(0, i, x): c for (i, x), c in alt(m).items()}
    assert verify(T)
    dt = {}
    for n in (6, 7, 8):
        V = template(n)
        Z = next(z for z in L[n] if pick(z) and pick(z, 1) and not pick(z, 2))
        i = next(w for w in V if w not in alt(n))
        c = V[i] // pick(Z)[i]
        assert c and {w: c * a for w, a in pick(Z).items()} == V
        dt[n] = {w: c * a for w, a in Z.items()}
    J = extend(dt, m)
    J.update({(0, i, x): c for (i, x), c in template(m).items()})
    assert verify(J)
    print("two exact joint lifts", m, len(T), len(J))
    for i in (0, 1):
        Y = {}
        for n in (6, 7, 8):
            Z = [z for z in L[n] if not pick(z)]
            X = next(z for z in Z if profile(z, n + 1)[0] == (4 if i == 0 else 2))
            Y[n] = X
        Z = extend(Y, m)
        assert verify(Z)
        out = profile(Z, m + 1)
        assert out == ({0: 4, 1: 2, 2: 0} if i == 0 else {0: 2, 1: 2, 2: 2})
        print("exact pure lift", m, len(Z), out)


def finish(m, D):
    # In both cases the surviving D has no occurrence of u.
    assert all(0 not in x for j, x in D)
    Y = expandD(m, D)
    U = {(0, i, w): c % P for (i, w), c in Y.items() if c % P}
    assert all(U[revw(w)] == c for w, c in U.items())
    U = {w: c for w, c in U.items() if w <= revw(w)}
    assert U

    def gen():
        for w in both(m, 1, 8, False):
            z = Counter()
            for v in symword(w):
                for h in (2, 3):
                    compcol(z, v, h)
            yield w, z
        B = Counter()
        for w, c in U.items():
            for v in symword(w):
                for h in (2, 3):
                    compcol(B, v, h, c)
        yield (-1, -1, ()), {r: c % P for r, c in B.items() if c % P}

    C = []
    for z in kernel(gen()):
        x = z.pop((-1, -1, ()), 0)
        if x:
            for w, v in U.items():
                z[w] = v * x % P
        C.append(z)
    M = make(m, C, len(C) // 2 + 3)
    K = rankmod(M)
    print("final joint check", m, len(C), M.shape[0] // 4, K.shape[1], flush=True)
    assert not K.size


def main(R):
    L = {m: list(ind(expanded(z) for z in B).values()) for m, B in R.items()}
    for m, V in L.items():
        for z in V:
            profile(z, m + 1)
    print("short profiles checked")
    print("length  gap_space  after_shear_and_reversal  after_pruning")
    for m in range(9, 22):
        D = exercise(m)
        if m <= 10:
            lengths(m, 4)
            lengths(m + 1, 3)
            extra(m, L)
            finish(m, D[0])
    print("PASS")


if __name__ == "__main__":
    main(short())
