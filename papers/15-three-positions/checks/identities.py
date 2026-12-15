"""Integer checks of the 17-column map and the four-position identity."""

from itertools import combinations, permutations, product
from math import prod

edges = list(combinations(range(3), 2))
orders = list(permutations(range(3)))


def rank(rows):
    prime = 1000003
    piv = {}
    for row in rows:
        v = [s % prime for s in row]
        for i in range(len(v)):
            c = v[i]
            if c == 0:
                continue
            if i in piv:
                v = [(a - c * b) % prime for a, b in zip(v, piv[i])]
            else:
                piv[i] = [a * pow(c, -1, prime) % prime for a in v]
                break
    return len(piv)


def epsilon(i, j, k):
    return 1 if (i + 1) % 3 == j else -1


def centered(order, p, v):
    i, j, k = order

    def g(a, b):
        if order.index(a) > order.index(b):
            a, b = b, a
        return -p[a] + (1 - p[a]) * v[b]

    def h(a, b):
        if order.index(a) > order.index(b):
            a, b = b, a
        return p[a] * v[b]

    def cyc(links):
        return prod(1 + x for x in links) - 1 - sum(links)

    all3 = [q for q in orders if epsilon(*q) == 1]
    P = [g(a, b) * g(a, c) - h(b, c) for a, b, c in all3]
    X = [g(a, b) * h(a, c) for a, b, c in orders]
    Y = [h(a, b) * h(a, c) for a, b, c in all3]
    U = [p[i] * v[j] * v[k] - p[i] * p[j] * v[k]]
    B = [cyc([g(a, b), h(a, c), h(b, c)]) for a, b, c in all3]
    B0 = [cyc([h(a, b) for a, b in edges])]
    xp = [epsilon(a, b, c) * p[b] * p[c] for a, b, c in orders]
    yp = [p[b] - p[c] for a, b, c in all3]
    assert sum(a * b for a, b in zip(X + Y, xp + yp)) == 0
    return P + X + Y + U + B + B0


def four(x):
    # Clear all denominators by multiplying by prod(x)^3.
    d = prod(x) ** 3

    def r(i, j):
        z = x[max(i, j)]
        return 1 - z, z

    A, B, C, D = x
    factor = (A - B) * (B - C) * (C - 1) * (D - 1) ** 2
    for a in range(4):
        val = 0
        for i, j, k in permutations(sorted(set(range(4)) - {a})):
            inv = sum(t > s for t, s in [(i, j), (i, k), (j, k)])
            E = [r(i, j), r(i, a), r(a, k)]
            num = prod(t[0] for t in E)
            den = prod(t[1] for t in E)
            val += (-1) ** inv * x[i] * (x[j] - 1) * (x[k] - 1) * num * (d // den)
        assert (
            val == [0, 0, factor * (d // (B * C * C * D)), factor * (d // (B * C * D * D))][a]
        )


if __name__ == "__main__":
    for p in [(7, 31, 59), (2, 11, 13), (5, 8, 21)]:
        rows = [
            centered(order, p, v)
            for order in orders
            for v in product(range(3), repeat=3)
            if v[order[0]] == 0
        ]
        assert rank(rows) == 16 and rank([v[:13] for v in rows]) == 12
        print("Triple rank with and without short cycles", p, 16, 12)
    for x in product(range(1, 8), repeat=4):
        four(x)
    print("PASS: cleared four-position factors on", 7**4, "integer inputs")
