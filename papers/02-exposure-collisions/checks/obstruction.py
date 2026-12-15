"""Check the linear relation on five graphs and three clique joins.

Python 3.11+, no external data. Both permutation enumeration and an
independent recurrence give every coefficient. Proper colourings use
a fixed labelled palette. The argument for all k is in Section 8.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from math import factorial

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

SETS = (
    "01 02 12 34 35 45", "01 02 13 24 35 45", "01 12 25 34 35 45",
    "02 14 25 34 35 45", "03 14 25 34 35 45",
)
WEIGHTS = (-1, -1, 6, -6, 2)


def graph(code, k):
    edges = {tuple(int(i) for i in tok) for tok in code.split()}
    assert len(edges) == 6 and all(0 <= a < b < 6 for a, b in edges)
    edges.update((i, j) for j in range(6, 6 + k) for i in range(j))
    return sorted(edges)


def direct(n, edges):
    # Charge each edge to the position of its later endpoint.
    count = Counter()
    for pos in permutations(range(n)):
        word = [0] * n
        for x, y in edges:
            word[max(pos[x], pos[y])] += 1
        count[tuple(word)] += 1
    assert sum(count.values()) == factorial(n)
    return count


def recurrence(n, edges):
    nbr = [0] * n
    for a, b in edges:
        nbr[a] |= 1 << b
        nbr[b] |= 1 << a

    @lru_cache(None)
    def rec(mask):
        if not mask:
            return {(): 1}
        out = Counter()
        for v in range(n):
            if mask >> v & 1:
                last = (mask & nbr[v]).bit_count()
                for w, a in rec(mask ^ (1 << v)).items():
                    out[w + (last,)] += a
        return out

    return rec((1 << n) - 1)


def check(k):
    total = Counter()
    counts = []
    n = 6 + k
    for factor, code in zip(WEIGHTS, SETS, strict=True):
        edges = graph(code, k)
        coefficients = direct(n, edges)
        assert coefficients == recurrence(n, edges)
        for word, amount in coefficients.items():
            total[word] += factor * amount
        counts.append(sum(all(c[a] != c[b] for a, b in edges)
                          for c in product(range(k + 2), repeat=n)))
    assert total and not any(total.values())
    if k == 0:
        assert len(total) == 45
    expected = factorial(k + 2)
    assert counts == [0, expected, 0, 0, 0]
    val = sum(a * b for a, b in zip(WEIGHTS, counts, strict=True))
    assert val == -expected
    print(f"k={k}: {len(total)} word coordinates, all zero; proper counts {counts}; weighted sum {val}")


if __name__ == "__main__":
    for k in range(3):
        check(k)
