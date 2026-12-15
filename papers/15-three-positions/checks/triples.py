"""Build both trees, census the connected triple profiles, count a suffix directly."""

from collections import Counter
from itertools import permutations, combinations
from math import prod


def poly_mul(p, q):
    out = Counter()
    for a, x in p.items():
        for b, y in q.items():
            out[tuple(t + s for t, s in zip(a, b))] += x * y
    return Counter({a: x for a, x in out.items() if x})


def polynomials():
    U, V, W = (tuple(int(i == j) for i in range(3)) for j in range(3))
    E = (0, 0, 0)

    def diff(i, j):
        return {i: 1, j: -1}

    f = {(1, 1, 1): 1}
    for a, b in [(U, E), (V, E), (W, E), (U, V), (V, W), (W, U)]:
        f = poly_mul(f, diff(a, b))
    X = poly_mul(poly_mul(poly_mul(f, {U: 1}), diff(V, E)), diff(W, E))
    Y = poly_mul(poly_mul(f, {U: 1}), diff(V, W))
    Z = poly_mul(f, {(1, 1, 0): 1})
    return X, Y, Z


def build(sign):
    X, Y, Z = polynomials()
    blocks = [
        (mode, t)
        for mode, P in [("X", X), ("Z", Z)]
        for t, c in sorted(P.items())
        for _ in range(max(0, sign * c))
    ]
    assert Counter(k for k, t in blocks) == {"X": 42, "Z": 12}
    A = []

    def new(parent=None):
        a = len(A)
        A.append(set())
        if parent is not None:
            A[a].add(parent)
            A[parent].add(a)
        return a

    hubs = [new()]
    for _ in range(len(blocks) + 5):
        hubs.append(new(hubs[-1]))
    for i in [1, 2, -2, -3]:
        v = new(hubs[i])
        new(v)
        new(v)
    for hub, (mode, (a, b, c)) in zip(hubs[3:-3], blocks):
        s = new(hub)
        i = new(s)
        j = new(i if mode == "X" else new(i))
        k = new(s)
        for p, d in [(i, a), (j, b), (k, c)]:
            assert len(A[p]) <= d
            while len(A[p]) < d:
                new(p)
    assert len(A) == 597 and sum(map(len, A)) == 2 * (len(A) - 1) and max(map(len, A)) == 5
    return A


def census(A):
    D = list(map(len, A))
    near = [(B | set().union(*(A[j] for j in B))) - {i} for i, B in enumerate(A)]
    pairs = Counter()
    triple = Counter()
    for i, M in enumerate(near):
        for j in M:
            pairs["D" if j in A[i] else "C", D[i], D[j]] += 1
        for j, k in permutations(M, 2):
            if k in near[j]:
                if j < k and i < j:
                    for l, m, n in permutations((i, j, k)):
                        desc = "".join(
                            "D" if q in A[p] else "C" for p, q in [(l, m), (l, n), (m, n)]
                        )
                        triple[desc, (D[l], D[m], D[n])] += 1
                continue
            # i is the unique middle of a distance-two interaction path.
            t = ("D" if j in A[i] else "C") + ("D" if k in A[i] else "C")
            if t != "CD":
                triple[t, (D[i], D[j], D[k])] += 1
    return Counter(D), pairs, triple


def minus(p, q):
    return Counter({v: p[v] - q[v] for v in p.keys() | q.keys() if p[v] != q[v]})


def four(A):
    # Read 2144 from the right. After two degree-four deletions count the
    # possible (one, two) degree deletions directly in the remaining graph.
    count = 0
    for i in range(len(A)):
        if len(A[i]) != 4:
            continue
        for j in range(len(A)):
            if i == j or len(A[j]) - (i in A[j]) != 4:
                continue
            rem = {i, j}
            d = [len(B - rem) for B in A]
            d[i] = d[j] = -1
            t = d.count(2)
            for h, r in enumerate(d):
                if r != 1:
                    continue
                (v,) = A[h] - rem
                count += t + (d[v] == 3) - (d[v] == 2)
    return count


def full_suffix():
    # Independently expand the crossing factors on the difference of four-site paths.
    X, _, _ = polynomials()
    out = Counter()
    for (i, j, k), h in X.items():
        for p in permutations(range(4)):
            d = [0] * 4
            for t, v in zip(p, [j, i, 3, k]):
                d[t] = v
            for mask in range(8):
                r = d[:]
                for t in range(3):
                    if mask >> t & 1:
                        r[max(p[t], p[t + 1])] -= 1
                out[tuple(r[::-1])] += h * (-1) ** (3 - mask.bit_count())
    return out


if __name__ == "__main__":
    A, B = build(1), build(-1)
    a, p, s = census(A)
    b, q, t = census(B)
    assert a == b and p == q
    print("Degree histogram", sorted(a.items()))
    print("Common ordered pair profile on interacting pairs", sum(p.values()))
    X, Y, Z = polynomials()
    gap = minus(s, t)
    assert gap == Counter(
        {(key, uvw): h for key, F in [("DC", X), ("CC", Y)] for uvw, h in F.items()}
    )
    print("PASS: connected triple profile differences exactly X and Y", len(X), len(Y))
    print("Delta for mixed paths at (5,4,3)", gap["DC", (5, 4, 3)])
    out = full_suffix()
    assert sum(v != 0 for v in out.values()) == 394
    assert (
        sum(h * prod(x**d for x, d in zip([7, 5, 3, 2], w)) for w, h in out.items()) == 884736
    )
    values = [four(G) for G in (A, B)]
    assert values[0] - values[1] == out[(2, 1, 4, 4)] == 14
    print("PASS: suffix 2144, counts divided by 593!", values, "gap 14")
