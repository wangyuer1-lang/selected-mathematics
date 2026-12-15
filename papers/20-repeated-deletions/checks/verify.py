"""Exact checks for Repeated two-vertex deletions. Standard library only."""
from collections import Counter
from itertools import combinations, permutations
from math import factorial


def covers(edges):
    vertices = sorted(set().union(*edges))
    family = []
    for size in range(len(vertices) + 1):
        for choice in combinations(vertices, size):
            C = set(choice)
            if any(smaller <= C for smaller in family):
                continue
            if all(C.intersection(e) for e in edges):
                family.append(C)
    return {"".join(map(str, sorted(c))) for c in family}


def patterns():
    cases = [
        ([(1, 2), (2, 3), (3, 4), (1, 4)], {"13", "24"}),
        ([(i, i+1) for i in range(1, 6)], {"135", "235", "245", "246", "1346"}),
        ([(1, 2), (2, 3), (1, 3), (1, 4), (4, 5), (1, 5)],
         {"124", "125", "134", "135", "2345"})
    ]
    for e, expected in cases:
        C = covers(e)
        assert C == expected
        print("Minimal covers", sorted(C, key=lambda x: (len(x), x)))
    values = []
    for d in range(4, 101):
        f = {d+1: 0}
        for k in range(d, 1, -1):
            f[k] = max(2, k-1) * (1+f[k+1])
        a = sum(factorial(i) for i in range(2, d))
        assert f[3] == a and f[4] == a//2-1
        bound = max(2*f[2], 4*f[3]+f[4])
        assert bound == 4*a + max(4, a//2-1)
        values.append(bound)
    assert values[:3] == [36, 143, 683]
    print("Recurrence checked for 4 to 100. First three bounds", values[:3])


def example():
    V = tuple(range(8))
    edges = {tuple(map(int, e)) for e in "03 06 12 14 15 16 25 26 27 34 35 37".split()}

    def adj(i, j):
        return (min(i, j), max(i, j)) in edges

    def canon(vs):
        return min(tuple(adj(i, j) for i, j in combinations(order, 2))
                   for order in permutations(vs))

    pairs = {}
    for i, j in combinations(V, 2):
        value = canon(set(V) - {i, j})
        pairs[i, j] = pairs[j, i] = value
    c = [Counter(pairs[i, j] for j in V if j != i) for i in V]
    totals = sum(c, Counter())
    assert all(n % 2 == 0 for n in totals.values())
    b = [sum(totals[pairs[i, j]] > 2 for j in V if j != i) for i in V]
    assert b == [5, 6, 6, 4, 6, 6, 5, 6]
    print("Repeated-pair degrees", b)
    card = 1
    W = tuple(v for v in V if v != card)
    d = [sum(adj(i, j) for j in V) for i in V]
    e = {k: sum(adj(k, j) for j in W) for k in W}
    maps = [p for p in permutations(W)
            if all(d[j] - e[k] in (0, 1) and c[j][pairs[card, k]] > 0
                   for j, k in zip(W, p))]
    assert maps == [(0, 2, 3, 4, 5, 6, 7), (0, 2, 3, 4, 7, 6, 5),
                    (0, 2, 3, 5, 7, 6, 4), (0, 2, 3, 7, 5, 6, 4)]
    T = [j for j, col in zip(W, zip(*maps)) if len(set(col)) > 1]
    assert T == [4, 5, 7]
    print("Admissible maps", maps)
    print("Names with multiple positions on card 1", T)


if __name__ == "__main__":
    patterns()
    example()
