"""Small tagged-block systems of 09. All tests use integer arithmetic."""

from itertools import combinations, permutations
import numpy as np
from linear import P, powers, mul, points, kernel, meet
from block_tests import bracket, tests, monomials, vand
from arm_base import alt, check, clean, canonical, inc
from collections import Counter


def system(n, d, kind, mark=-1):
    words = [(p, c) for p, c in bracket(tuple(range(n))) if p[0] < p[-1]]
    exps = []
    for p, c in words:
        t = d - sum(mark not in (i, j) for i, j in zip(p, p[1:]))
        exps.append(powers(n, t) if t >= 0 else ())
    L = sum(map(len, exps))
    X = points(n, (L if kind == "F" else L // 2) + 32)
    rows = []
    for (p, c), V in zip(words, exps):
        if not V:
            continue
        z = X[list(p)]
        y = c * mul((X[j] - X[i]) ** (1 + (mark not in (i, j))) for i, j in zip(p, p[1:])) % P
        f = y * z[0] * z[-1] % P
        factors = (
            (f * z[0] * z[-1] % P) if kind == "F" else tests(f if kind == "star" else y, z)
        )
        rows.append(
            factors[:, None] * np.tile(monomials(X, V), (len(factors) // X.shape[1], 1)) % P
        )
    return np.column_stack(rows), words, exps


def projected(n, d, kind):
    H = {}
    for mark in range(n) if kind == "star" else [-1]:
        M, W, E = system(n, d, kind, mark)
        K = kernel(M)
        off = 0
        for (p, c), V in zip(W, E):
            L = len(V)
            for v in (p, p[::-1]):
                b = v.index(mark) if mark >= 0 else -1
                if b not in H:
                    H[b] = np.eye(L, dtype=np.int64)
                if not H[b].size:
                    continue
                D = {u: i for i, u in enumerate(V)}
                lab = [D[tuple(u[i] for i in v)] for u in V]
                H[b] = meet(H[b], K[off : off + L][np.argsort(lab)])
            off += L
        if len(H) == n and not any(z.size for z in H.values()):
            break
    print(kind, n, [H[b].shape[1] for b in sorted(H)], flush=True)
    return H


def classify(n, d, kind, H):
    V = powers(n, d + 1 - n)
    X = points(n, 2 * len(V) + 16)
    W = [p for p in permutations(range(n)) if p[0] < p[-1]]
    samples = []
    for p in W:
        z = X[list(p)]
        main = monomials(z, V) @ H % P
        G = vand(z) ** 2 % P
        if kind == "F":
            base = G * (z[0] * z[-1] % P) ** 2 % P
        else:
            base = tests(G, z)
        samples.append(base[:, None] * np.tile(main, (len(base) // X.shape[1], 1)) % P)
    rows = []
    for u in permutations(range(n - 1)):
        coeff = dict(bracket(u + (n - 1,), False))
        rows.append(np.column_stack([coeff.get(p, 0) * B for p, B in zip(W, samples)]))
    M = np.vstack(rows)
    K = kernel(M)
    print("    all brackets", M.shape[1], K.shape[1], flush=True)
    line = (kind, n) in [("F", 3), ("S", 4)]
    assert K.shape[1] == int(line)
    if line:
        assert H.shape[1] == 1 and np.all(K == 1)
    return K


def test_alt():
    for m in range(4, 8):
        for s in range(3):
            H = Counter()
            for (i, x), v in alt(m).items():
                for e in combinations([0, m - 1], s):
                    X = x
                    for j in e:
                        X = inc(X, j)
                    H[canonical(-1, X)] += v
            assert check(clean(H))
    print("unmarked alternating sums: integer recursion passed")


if __name__ == "__main__":
    test_alt()
    for kind in ("S", "F"):
        for n in range(2, 8):
            H = projected(n, 6, kind)[-1]
            assert bool(H.size) == ((kind, n) in [("S", 4), ("F", 3), ("F", 4)])
            if H.size:
                classify(n, 6, kind, H)
    for n in range(3, 8):
        H = projected(n, 4, "star")
        assert len(H) == n and not any(x.size for x in H.values())
    print("PASS")
