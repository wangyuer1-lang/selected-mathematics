"""Integer checks of deck differentiation, layer inversion and examples."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import factorial
import networkx as nx


def joint(G, t):
    # Induced edges in lexicographic order. Words have the first bit at the left.
    data = defaultdict(Counter)
    for V in permutations(G.nodes(), t):
        f = tuple(int(G.has_edge(x, y)) for x, y in combinations(V, 2))
        row = [0] * (1 << t)
        for x in G:
            if x not in V:
                idx = 0
                for y in V:
                    idx = 2 * idx + int(G.has_edge(x, y))
                row[idx] += 1
        data[f][tuple(row)] += 1
    return data


def derivative(poly):
    out = Counter()
    for x, a in poly.items():
        for i, d in enumerate(x):
            if d:
                y = x[:i] + (d - 1,) + x[i+1:]
                out[y] += a * d
    return out


def layers(poly, degree):
    out = [Counter() for _ in range(degree+1)]
    for x, a in poly.items():
        out[x[0]][x[1:]] += a
    return out


def check(G, stats):
    n = len(G)
    conn = nx.is_connected(G)
    deck = [G.subgraph([z for z in G if z != v]).copy() for v in G]
    assert conn == (sum(nx.is_connected(C) for C in deck) >= 2)
    stats["graphs"] += 1
    stats["connected"] += int(conn)
    for t in range(1, n):
        N = n - t
        table = joint(G, t)
        observed = defaultdict(Counter)
        for C in deck:
            for f, c in joint(C, t).items():
                observed[f].update(c)
        assert set(table) == set(observed)
        for f, target in table.items():
            b = observed[f]
            assert derivative(target) == b
            assert sum(b.values()) == N * sum(target.values())
            stats["derivative tests"] += 1
            if N >= 2:
                active = lambda poly: {i for w in poly for i, a in enumerate(w) if a}
                assert active(target) == active(b)
            if not conn:
                continue
            A, B = layers(target, N), layers(b, N-1)
            u = [0] * (N+1)
            for j in reversed(range(N)):
                total = sum(B[j].values()) - (j+1) * u[j+1]
                u[j], rem = divmod(total, N-j)
                assert rem == 0
            assert u == [sum(a.values()) for a in A]
            stats["scalar recursions"] += 1
            if u[0] == 0:
                recovered = Counter()
                for j in range(N):
                    diff = B[j].copy()
                    diff.subtract(derivative(recovered))
                    assert all(w >= 0 and w % (j+1) == 0 for w in diff.values())
                    recovered = Counter({x: w//(j+1) for x, w in diff.items() if w})
                    assert recovered == A[j+1]
                stats["empty-layer inversions"] += 1
        if n == 7 and t == 2:
            assert table[(0,)] == Counter({(2,1,1,1): 14, (1,2,2,0): 14})


def vandermonde(b):
    halves = [Counter(), Counter()]
    for p in permutations(range(b)):
        parity = sum(x > y for x, y in combinations(p, 2)) % 2
        halves[parity][p] += 1
    assert not halves[0].keys() & halves[1].keys()
    assert sum(map(len, halves)) == factorial(b)
    assert derivative(halves[0]) == derivative(halves[1])


if __name__ == "__main__":
    stats = Counter()
    for G in nx.graph_atlas_g():
        if 3 <= len(G) <= 6:
            check(G, stats)
    assert stats["graphs"] == 205
    print("All orders 3-6", dict(stats))
    extra = Counter()
    check(nx.cycle_graph(7), extra)
    print("Seven-cycle", dict(extra))
    for b in range(2, 9):
        vandermonde(b)
    assert 4**26 > 2*28*27*3**26
    assert 4**25 < 2*27*26*3**25
    print("Vandermonde 2-8, pair estimate and seven-cycle profile passed.")
