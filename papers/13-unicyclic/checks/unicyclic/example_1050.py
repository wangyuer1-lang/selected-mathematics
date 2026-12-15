"""Exact arithmetic for the two 1050-period lists in 07.
For each independent coordinate this code checks every translated
correlation below the obstruction order against its reflection. The
factorization argument in 07 then covers all orders through nine.
"""

from itertools import combinations_with_replacement
from math import prod
from collections import Counter


def r25(t):
    return 25 * (t % 25 == 0) - 5 * (t % 5 == 0)


def r35(t):
    return (5 * (t % 5 == 0) - 1) * (7 * (t % 7 == 0) - 1)


def compare(v, limit):
    n = len(v)

    def oriented(js):
        return sum(prod(v[(b + t) % n] for t in js) for b in range(n))

    for k in range(1, limit + 1):
        count = 0
        for tail in combinations_with_replacement(range(n), k - 1):
            js = (0,) + tail
            assert oriented(js) == oriented(tuple(-t for t in js))
            count += 1
        print("length", n, "order", k, "representatives checked", count)


def local(v):
    return sum((u * v[j - 1]) ** 5 for j, u in enumerate(v))


def adjacent_pairs(v):
    n = len(v)
    return Counter((u + 2, v[(j + d) % n] + 2) for j, u in enumerate(v) for d in (-1, 1))


if __name__ == "__main__":
    A = tuple(r25(t) + r35(t - 1) for t in range(175))
    D = (4, 5, 1, -4, -5, -1)
    compare(A, 3)
    compare(D, 5)
    x, y = (tuple(100 + D[t % 6] + A[sign * t % 175] for t in range(1050)) for sign in (1, -1))
    assert Counter(x) == Counter(y)
    assert min(x) == 84 and max(x) == 129 and sum(x) == 105000
    print("first 12", x[:12], y[:12])
    print("vertices per graph", len(x) + sum(x))
    for v in (x, y):
        C = adjacent_pairs(v)
        assert 2 * local(v) == sum(((a - 2) * (b - 2)) ** 5 * c for (a, b), c in C.items())
        print("sum over edges of (leaf count product)^5", local(v))
    assert local(x) - local(y) == 17010000000
    print("difference", local(x) - local(y))
    print("dihedral order-ten difference", 2 * (local(x) - local(y)))
    print("PASS")
