"""Exact checks for Vertex-exposure reconstruction of cacti with triangles and squares.

Python 3.10+; standard library only. Run: python -B checks/verify.py
The finite checks are independent of the proof.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product, combinations
from math import factorial, prod


def lowered(w):
    for j, x in enumerate(w):
        if x:
            yield x, w[:j] + (x - 1,) + w[j + 1:]


@cache
def epsilon(w):
    n = len(w)
    if sum(w) != n - 1:
        return 0
    if n == 1:
        return 1
    total = 0
    for j in range(1, n):
        l, r = w[:j], w[j:]
        total += epsilon(l) * sum(x * epsilon(q) for x, q in lowered(r))
        total -= epsilon(r) * sum(x * epsilon(q) for x, q in lowered(l))
    return F(total, 2 * (n - 1))


@cache
def n1(w):
    a = sum(w) - len(w) + 1
    if a <= 0:
        return epsilon(w)
    return F(sum(x * n1(q) for x, q in lowered(w)), a)


def delta_sum(words, t, p):
    @cache
    def rec(w, k):
        if k == 0:
            return n1(w) * F(t) ** (sum(w) - len(w) + 1)
        if k >= len(w):
            return 0
        total = 0
        for j in range(1, len(w)):
            l, r = w[:j], w[j:]
            total += p[len(l)] * n1(l) * rec(r, k - 1)
            total -= p[len(r)] * n1(r) * rec(l, k - 1)
        return F(total, k * (t - 1))
    return sum(cnt * sum(rec(w, k) for k in range(len(w))) for w, cnt in words.items())


def words_of(n, edges, weights):
    nb = [set() for _ in range(n)]
    for u, v in edges:
        nb[u].add(v)
        nb[v].add(u)
    return Counter(tuple(weights[v] + len(nb[v].intersection(order[:j]))
                         for j, v in enumerate(order)) for order in permutations(range(n)))


def components(vertices, edges):
    rest = set(vertices)
    while rest:
        comp = {rest.pop()}
        while True:
            nxt = {v for u, v in edges if u in comp and v in rest}
            nxt |= {u for u, v in edges if v in comp and u in rest}
            if not nxt:
                break
            comp.update(nxt)
            rest.difference_update(nxt)
        yield comp


def direct(n, bridges, cycles, weights, t, p):
    total = 0
    for breaks in product(*cycles):
        tree = (bridges | set().union(*cycles)) - set(breaks)
        assert len(tree) == n - 1
        for mask in range(1, 1 << n):
            part = {i for i in range(n) if mask & (1 << i)}
            if len(list(components(part, tree))) != 1:
                continue
            marks = sum(v in part for u, v in breaks) + sum(weights[v] for v in part)
            rest = set(range(n)) - part
            total += t ** marks * prod(p[len(c)] for c in components(rest, tree))
    return total


def check_words():
    examples = [
        (1, [], []), (3, [(0, 1), (1, 2)], []), (3, [], [(0, 1, 2)]),
        (4, [], [(0, 1, 2, 3)]), (5, [(0, 4)], [(0, 1, 2, 3)]),
        (5, [], [(0, 1, 2), (2, 3, 4)]),
        (6, [(2, 3)], [(0, 1, 2), (3, 4, 5)]),
        (6, [], [(0, 1, 2), (2, 3, 4, 5)]),
        (6, [(0, 4), (2, 5)], [(0, 1, 2, 3)]),
        (7, [], [(0, 1, 2, 3), (3, 4, 5, 6)]),
    ]
    trials = 0
    for n, bridges, lists in examples:
        cycles = [tuple(zip(c, c[1:] + c[:1])) for c in lists]
        edges = set(bridges).union(*cycles)
        for weights in ([0] * n, [1] + [0] * (n - 1)):
            words = words_of(n, edges, weights)
            assert sum(words.values()) == factorial(n)
            assert sum(freq * n1(w) for w, freq in words.items()) == prod(map(len, cycles))
            for t, p in ((-1, [0, 2, 7, 3, 17, 11, 5, 19]), (3, [0, 1, -2, -5, 4, 6, 9, -1])):
                assert delta_sum(words, t, p) == direct(n, set(bridges), cycles, weights, t, p)
                trials += 1
    return trials


def arcs(a, size):
    return [tuple((start + j) % 4 for j in range(length)) for start in range(4)
            for length in range(1, 4) if sum(a[(start + j) % 4] for j in range(length)) == size]


def check_masses(limit=12):
    trials, rows = 0, Counter()
    for a in product(range(1, limit + 1), repeat=4):
        n = sum(a)
        if 2 * max(a) > n:
            continue
        halves = arcs(a, F(n, 2))
        trials += 1
        if halves:
            assert len(halves) in (2, 4)
            if len(halves) == 4:
                assert a[:2] == a[2:]
            elif 2 * max(a) == n:
                i = a.index(max(a))
                u = min(a[(i + 1) % 4], a[(i - 1) % 4])
                b = max(a) - u
                assert len(arcs(a, b)) in (1, 2)
                assert all(len(p) == 2 for p in arcs(a, b))
            else:
                s = max(a)
                u = n // 2 - s
                if a.count(s) == 1 and len(arcs(a, s)) > 1:
                    assert len(arcs(a, s)) == 2
                    assert sorted(a) == sorted((u, s - u, 2 * u, s))
                if a.count(s) == 2 and 2 * u > s:
                    assert len(arcs(a, 2 * u)) == 1
            continue
        h = max(x for x in range(1, (n + 1) // 2) if arcs(a, x))
        assert h >= max(a)
        short = arcs(a, h)
        if len(short) == 1:
            continue
        signature = (len(short), sum(3 - len(p) for p in short))
        rows[signature] += 1
        choices = [v[i:] + v[:i] for v in (a, a[::-1]) for i in range(4)]
        if signature == (2, 2):
            assert any(x == z and y < w < h == x + y for x, y, z, w in choices)
        elif signature == (2, 3):
            assert any(w == h == x + y and z < x for x, y, z, w in choices)
        elif signature == (3, 4):
            assert any(w == h == x + y and z == x for x, y, z, w in choices)
        else:
            raise AssertionError(a)
    assert len(rows) == 3
    return trials, dict(sorted(rows.items()))


def check_positions():
    # Formal coefficient checks: one can take arbitrary site evaluations Z and U.
    tests = 0
    for t in (-2, 2, 5):
        y, z = t - 1, 1 + t
        for u, f in [((2, 3, 7, 11), (5, 3, -11, 8)), ((3, 3, 2, 2), (2, -7, 4, 1))]:
            obs = Counter()
            for order in permutations(range(4)):
                vals = []
                for r, i in enumerate(order):
                    d = sum((j - i) % 2 for j in order[:r])
                    vals.append(f[i] + (t ** d - 1) * u[i])
                for i, j in combinations(range(4), 2):
                    obs[i + 1, j + 1] += F(vals[i] * vals[j], 8)
            m12, m13, m14, m34 = (obs[i] for i in [(1, 2), (1, 3), (1, 4), (3, 4)])
            a, b = (m13 - m12) / y, (m14 - m12) / y
            P = (z * a - b) / ((z - 1) * (z - 2))
            Q = a - (z - 1) * P
            three_Z = m12 - 2 * y * P
            C = F(sum(u[i] * u[i - 1] for i in range(4)), 4)
            D = ((m34 - three_Z - y * (2 * (1 + z) * P + 2 * z * Q)) / y**2 - 2 * z * C) / z**2
            assert 4 * C + 2 * D == sum(i*j for i, j in combinations(u, 2))
            tests += 1
    return tests


if __name__ == "__main__":
    print("Word vs marked-tree evaluations:", check_words())
    print("Central mass lists and tie classes:", check_masses())
    print("Four-position tests:", check_positions())
