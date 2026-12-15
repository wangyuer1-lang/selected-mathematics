"""Verify the nested-set example, the transfer matrices and the nine junctions.
All computations use integers. Requires Python 3.10+.
"""

from collections import defaultdict, Counter
from itertools import combinations, product
from functools import lru_cache, reduce
from math import factorial

from collections import defaultdict


def three(w):
    # key = first, last, #0, #1, e(0), e(0&1)
    f = defaultdict(int)
    for a in range(3):
        f[(a, a, 0, 0, 0, 0)] = 1
    for t, c in enumerate(w):
        out = defaultdict(int)
        for (r, l, i, j, u, v), a in f.items():
            for b in [r] if t == 0 else range(3):
                for x in range(3) if c == "b" else [None]:
                    out[
                        r,
                        b,
                        i + (b == 0) + (x == 0),
                        j + (b == 1) + (x == 1),
                        u + (t > 0 and l == b == 0) + (b == x == 0),
                        v + (t > 0 and max(b, l) < 2) + (x is not None and max(b, x) < 2),
                    ] += a
        f = out
    z = defaultdict(int)
    for (r, l, i, j, u, v), a in f.items():
        z[i + j, i, v + (max(l, r) < 2), u + (l == r == 0)] += a
    return z


def mul(A, B):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*B)) for row in A)


def diagonal(v):
    return tuple(tuple(x if i == j else 0 for j in range(len(v))) for i, x in enumerate(v))


def tr(M):
    return sum(M[i][i] for i in range(len(M)))


def tables(x, h, cycle=(3, 4)):
    n = len(x)
    K = tuple(tuple(x[max(i, j)] for j in range(n)) for i in range(n))
    W = mul(diagonal(h), K)
    W1 = mul(K, diagonal(h))

    def cell(l):
        if l == 0:
            return W
        if l == 2:
            return mul(diagonal([sum(row) for row in W1]), W)
        M = K
        for t in range(l - 1):
            M = mul(W1, M)
        return mul(diagonal([M[i][i] for i in range(n)]), W)

    return [cell(l) for l in [0, 2, *cycle]]


def evalz(T, L, S):
    Z, Y, A, B = T
    Mp, Mm = mul(Y, Z), mul(Z, Y)
    M = diagonal([1] * len(Y))
    for a, s in zip(L, S):
        M = mul(M, mul(A if a == "a" else B, Mp if s == 1 else Mm))
    return tr(M)


def matrix_product(A, B):
    C = [[Counter(), Counter()], [Counter(), Counter()]]
    for i, j, k in product(range(2), repeat=3):
        for (n, e), v in A[i][j].items():
            for (s, r), w in B[j][k].items():
                C[i][k][n + s, e + r] += v * w
    return C


@lru_cache(None)
def transition(length):
    A = [[Counter(), Counter()], [Counter(), Counter()]]
    for i, j in product(range(2), repeat=2):
        for word in product(range(2), repeat=max(0, length - 1)):
            w = (i,) + word + (i,)
            edges = i * j
            if length == 2:
                edges += i * word[0]  # one pendant edge
            if length >= 3:
                edges += sum(a * b for a, b in zip(w, w[1:]))
            A[i][j][i + sum(word), edges] += 1
    return A


def prefix(X, S):
    cells = []
    for v, s in zip(X, S):
        cells += [3 if v == "a" else 4] + ([2, 0] if s == 1 else [0, 2])
    M = transition(cells[0])
    for c in cells[1:]:
        M = matrix_product(M, transition(c))
    return M[0][0] + M[1][1]


def cut_rows(w):
    for s in combinations([j for j in range(12) if w[j] == "b"], 4):
        if any((j + 1) % 12 in s for j in s):
            continue
        z = [
            sum(1 + (w[j % 12] == "b") for j in range(a + 1, b))
            for a, b in zip(s, s[1:] + (s[0] + 12,))
        ]
        yield tuple(i + 1 for i in s), sorted(z, reverse=True)


def triple(W):
    a, b, c = W[0]
    d, e, f = W[1]
    g, h, i = W[2]
    return (
        tr(W),
        a * e + a * i + e * i - b * d - c * g - f * h,
        a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g),
    )


def check():
    p, q = "abba", "baab"
    w1, w2 = p + p + q, p + q + q
    assert (w1, w2) == ("abbaabbabaab", "abbabaabbaab")
    for w in (w1, w2):
        for row in cut_rows(w):
            print(w, *row)
    first, second = map(three, (w1, w2))
    assert sum(first.values()) == sum(second.values()) == 3**18
    assert {c: n for c, n in first.items() if c[1] == 0} == {
        c: n for c, n in second.items() if c[1] == 0
    }
    diff = sorted(
        c for c in first.keys() | second.keys() if first.get(c, 0) != second.get(c, 0)
    )
    print("Different entries", len(diff), "first", diff[0], first[diff[0]], second[diff[0]])
    assert len(diff) == 2175
    assert (first[14, 6, 6, 5], second[14, 6, 6, 5]) == (1, 0)
    print("Orders per pair", factorial(6) * factorial(8) * factorial(4))
    T = tables((1, 0, 1), (1, 1, 1))
    A, B = T[:2]
    P, Q = (reduce(mul, [A if c == "a" else B for c in w]) for w in (p, q))
    print("P,Q", P, Q)
    W1, W2 = mul(mul(P, P), Q), mul(mul(P, Q), Q)
    assert triple(W1) == (3299685, 3527820, 46656)
    assert triple(W2) == (3299715, 3526740, 46656)
    for W, table in ((W1, first), (W2, second)):
        assert tr(W) == sum(n for (b, a, v, u), n in table.items() if v == u)
        print("Trace, second coefficient, determinant", triple(W))
    L, S, R = ["abaabaaba", [-1, -1, -1, 1, 1, 1, -1, -1, 1], [-1, -1, -1, 1, 1, -1, 1, 1, 1]]
    C, D = prefix(L, S), prefix(L, R)
    assert C == D and sum(C.values()) == 2**57 and C[57, 66] == 1
    vals = evalz(T, L, S), evalz(T, L, R)
    print("Nine junctions", vals)
    assert vals == (119093269625666497393, 119093270006649831505)
    print("PASS: nested sets, repeated cycles, orientations at nine junctions")


if __name__ == "__main__":
    check()
