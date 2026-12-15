"""Distinguish the seven-vertex tree with three arms of length two
from every seven-vertex caterpillar by counting literal exposure words.
"""

from collections import Counter
from itertools import permutations
from sparse_rank import kernel
from linear import powers


def enumerator(edges):
    G = [[] for _ in range(7)]
    for i, j in edges:
        G[i].append(j)
        G[j].append(i)
    E = Counter()
    for p in permutations(range(7)):
        S = set()
        w = []
        for i in p:
            w.append(sum(j in S for j in G[i]))
            S.add(i)
        E[tuple(w)] += 1
    return E


def caterpillar(x):
    e = [(i, i + 1) for i in range(len(x) - 1)]
    j = len(x)
    for i, d in enumerate(x):
        for _ in range(d):
            e.append((i, j))
            j += 1
    assert j == 7
    return e


def graphs():
    for n in range(1, 6):
        for x in powers(n, 7 - n):
            if x[0] and x[-1] and x <= x[::-1]:
                yield x, enumerator(caterpillar(x))
    yield (), enumerator([(0, 1), (0, 2), (0, 3), (1, 4), (2, 5), (3, 6)])


if __name__ == "__main__":
    B = list(graphs())
    Z = list(kernel(B))
    print("seven-vertex caterpillars", len(B) - 1, "extra tree 1", "nullity", len(Z))
    assert len(B) == 11 and len(Z) == 0
    print("PASS")
