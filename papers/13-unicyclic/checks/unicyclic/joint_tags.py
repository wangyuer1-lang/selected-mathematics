"""Bounded tagged systems for degree nine. See 10_Unicyclic."""

from itertools import permutations
from collections import Counter
import numpy as np
from arm_tags import projected
from block_tests import system, bracket, tests, monomials, vand
from arm_base import inc
from linear import P, points, powers, mul, kernel


def all_rows(n, kind, H):
    X = points(n, 18)
    W = [p for p in permutations(range(n)) if p[0] < p[-1]]
    samples = []
    star = kind == "star"
    mark = n // 2 if star else -1
    for p in W:
        z = X[list(p)]
        b = p.index(mark) if star else -1
        if star:
            E = [i for i in range(n - 1) if b not in (i, i + 1)]
            V = powers(n, 5 - len(E))
            G = mul([vand(z), z[0], z[-1]] + [z[i + 1] - z[i] for i in E])
        else:
            V = powers(n, 8 - n)
            G = vand(z) ** 2 % P
        main = monomials(z, V) @ H[b] % P
        base = G * (z[0] * z[-1] % P) ** 2 % P if kind == "F" else tests(G, z)
        samples.append(base[:, None] * np.tile(main, (len(base) // X.shape[1], 1)) % P)
    rows = []
    for u in permutations(range(n - 1)):
        coeff = dict(bracket(u + (n - 1,), False))
        rows.append(np.column_stack([coeff.get(p, 0) * B for p, B in zip(W, samples)]))
    M = np.vstack(rows)
    K = kernel(M)
    print("   all orders", n, M.shape[1], K.shape[1], flush=True)
    if not star:
        assert K.shape[1] == 0
        return
    assert K.shape[1] == 1
    # Undo all factors except the two endpoint powers. For each location b
    # of the marked block check a single position polynomial for all orders.
    shapes = {}

    def keep(b, D):
        Y = {k: c % P for k, c in D.items() if c % P}
        if b in shapes:
            assert shapes[b] == Y
        assert Y
        shapes[b] = Y

    for j, p in enumerate(W):
        b = p.index(mark)
        E = [i for i in range(n - 1) if b not in (i, i + 1)]
        V = powers(n, 5 - len(E))
        assert H[b].shape[1] == 1
        Z = {x: int(a) * int(K[j, 0]) % P for x, a in zip(V, H[b][:, 0]) if a}
        for i in E:
            D = Counter()
            for x, c in Z.items():
                D[inc(x, i + 1)] += c
                D[inc(x, i)] -= c
            Z = D
        keep(b, Z)
        keep(n - 1 - b, {x[::-1]: a for x, a in Z.items()})
    assert len(shapes) == n
    V = powers(n, 6)
    T = np.zeros((len(V), n), dtype="int64")
    for i, Z in shapes.items():
        for x, c in Z.items():
            T[V.index(inc(x, i)), i] = c
    K = kernel(T)
    assert K.shape[1] == 1 and np.all(K == 1)
    print("   weighted sum has exactly the constant relation")


if __name__ == "__main__":
    for n in range(2, 8):
        M, _, _, _ = system(n, 6)
        assert not kernel(M).size
    print("degree-six quotients of paths: injective")
    for kind in ("F", "S"):
        for n in range(2, 9):
            H = projected(n, 7, kind)
            if n in ([3, 4] if kind == "F" else [4]):
                continue
            if H[-1].size:
                assert n in (5, 6)
                all_rows(n, kind, H)
    for n in range(3, 9):
        H = projected(n, 5, "star")
        assert len(H) == n
        if n in (4, 5):
            all_rows(n, "star", H)
        else:
            assert not any(x.size for x in H.values())
    # The first two recurrence rows, after using the first row twice.
    for m in range(9, 29):
        for s in (4, 5):
            M = m - s + 1
            if M == 4:
                assert 2 * (1 + s) % P
            elif M >= 5:
                a = -(M + s - 3) * pow(1 + s, -1, P) % P
                b = -(M + s - 4) * pow(2 + s, -1, P) * a % P
                assert ((1 + s) * b + s * a + M + s - 4) % P
    print("spider length recurrences: full rank")
    print("PASS")
