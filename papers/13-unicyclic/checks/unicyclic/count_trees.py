"""Audit the intersection readout using only adjacency lists.
The count code here does not restrict the cut or the marker location.
It uses the m=9 basis and the same five row labels as joint_series.py.
"""

from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, prod

from joint_series import zero


def tree(x, marker):
    # Positions zero-based. Add the leaves and then the optional arm.
    graph = [[] for _ in x]

    def edge(i, j):
        graph[i].append(j)
        graph[j].append(i)

    def leaf(i):
        graph.append([])
        edge(i, len(graph) - 1)

    for i in range(1, len(x)):
        edge(i - 1, i)
    for i, b in enumerate(x):
        for _ in range(b):
            leaf(i)
    if marker is not None:
        leaf(marker)
        leaf(len(graph) - 1)
    return graph


@cache
def read(x, marker):
    G = tree(x, marker)
    # In a tree three distinct outward two-step walks from the same
    # vertex with different first edges give the required induced subtree.
    C = sum(
        prod(len(G[u]) - 1 for u in chosen) for adj in G for chosen in combinations(adj, 3)
    )
    inner = [len(adj) - 1 for adj in G if len(adj) > 1]
    B = tuple(sorted(inner)) if len(inner) == 2 else ()
    return B, C


def score(w, i):
    n = len(w)
    z = Counter()

    def pair(x, a, y, b, count):
        L, h = read(x, a)
        R, k = read(y, b)
        if L and k:
            z[L] += count * k
        if R and h:
            z[R] += count * h

    for t, d in enumerate(w):
        for b in range(d + 1):
            a = comb(d, b)
            x, y = w[:t] + (b,), (d - b,) + w[t + 1 :]
            if 0 < t < n - 1:
                if i <= t:
                    pair(x, i, y, None, a)
                if i >= t:
                    pair(x, None, y, i - t, a)
            # Singleton in any position, with the other path spanning the union.
            y = w[:t] + (d - b,) + w[t + 1 :]
            if i == t:
                pair((b,), 0, y, None, a)
            pair((b,), None, y, i, a)
    return z


def trial():
    labels = [(1, 1), (1, 2), (1, 3), (1, 4), (2, 2)]
    target = [
        [-4, -5, -4, -15, -10],
        [3, 2, 6, 7, 0],
        [-2, -3, -4, -5, -4],
        [0, 0, 0, 0, -2],
        [3, 5, 8, 7, 12],
    ]
    V = zero(9)
    M = [[0] * 5 for _ in range(5)]
    for j, F in enumerate(V):
        for (i, w), coeff in F.items():
            s = score(w, i)
            for r, label in enumerate(labels):
                M[r][j] += coeff * s[label]
    print("both placements of the two readouts, including all singleton splits")
    for row, expected in zip(M, target):
        print(*row)
        assert row == [2 * t for t in expected]
    print("PASS")


if __name__ == "__main__":
    trial()
