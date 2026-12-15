"""Exact checks for the 26-vertex bipartite example, Python 3.10+, no imports
outside the standard library. Run python check_bipartite.py from any directory.

The exposure check conditions on the positions of the five terminals, the
sixth row and the four incidence columns. The base needs only its A5 symmetry.
"""
from collections import Counter
from itertools import combinations, permutations
from math import factorial

T = tuple(range(5))
STAR = 5
Y = (6, 7, 8, 9)
PAIRS = dict(zip(combinations(T, 2), range(10, 20)))
ROWS = tuple(combinations(Y, 2))
RHO = (1, 0, 2, 3, 4)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def sign(p):
    return (-1)**sum(a > b for a, b in combinations(p, 2))


def edge(i, j):
    return (i, j) if i < j else (j, i)


def cycle(p):
    return tuple(sorted(edge(p[i], p[i-1]) for i in T))


CYCLES = dict(zip(sorted({cycle(p) for p in permutations(T) if sign(p) == 1}),
                  range(20, 26)))
BASE = {(i, v) for ij, v in PAIRS.items() for i in ij}
BASE.update((PAIRS[ij], z) for c, z in CYCLES.items() for ij in c)


def graph(p):
    return BASE | {(i, j) for i, row in enumerate(p + (STAR,))
                   for j in ROWS[row]}


def verify_structure():
    check(len(CYCLES) == 6, "cycle orbit")
    for p in permutations(T):
        images = {tuple(sorted(edge(p[i], p[j]) for i, j in c)) for c in CYCLES}
        check((images == set(CYCLES)) == (sign(p) == 1), "base action")
    for p in (T, RHO):
        g = graph(p)
        a = [set() for _ in range(26)]
        left = set(T) | {STAR} | set(CYCLES.values())
        for i, j in g:
            check((i in left) != (j in left), "bipartition")
            a[i].add(j)
            a[j].add(i)
        seen = {STAR}
        for _ in range(25):
            seen |= set().union(*(a[u] for u in seen))
        check(len(seen) == 26 and len(g) == 62, "order, connectivity, size")
        check(list(map(len, a)) == [6]*5 + [2] + [3]*4 + [5]*16, "degrees")
        check({u for u in range(10, 26) if a[u].intersection(T)}
              == set(PAIRS.values()), "pair vertex recognition")
    for y in permutations(Y):
        action = tuple(ROWS.index(edge(y[i-6], y[j-6])) for i, j in ROWS)
        check(sign(action) == 1, "action on all six rows")
    print("Connected bipartite graphs, 26 vertices and 62 edges.")
    print("Any isomorphism would require opposite parities on the five terminals.")


def verify_incidence():
    # Relative order of the ten incidence vertices fixes which endpoint
    # contributes to every edge. Compress placements with identical edge sets.
    patterns = Counter()
    for p in permutations(T):
        for y in permutations(Y):
            pattern = tuple((i, j) for i, u in enumerate(p + (STAR,))
                            for j, label in enumerate(y) if label in ROWS[u])
            patterns[sign(p), pattern] += 1
    check(sum(patterns.values()) == factorial(5)*factorial(4), "placement count")
    count = 0
    for cols in combinations(range(10), 4):
        rows = sorted(set(range(10)) - set(cols))
        for star in rows:
            pos = [i for i in rows if i != star] + [star]
            # Each exponent is at most three. Base four encoding is injective.
            weight = {(i, j): 4**max(pos[i], cols[j])
                      for i in range(6) for j in range(4)}
            diff = Counter()
            for (s, pattern), multiplicity in patterns.items():
                word = sum(weight[e] for e in pattern)
                diff[word] += s*multiplicity
            check(not any(diff.values()), "incidence law for positions %s" % pos)
            count += 1
    check(count*sum(patterns.values()) == factorial(10), "order coverage")
    print("Equal even/odd counts in", count, "relative position classes.")
    print("All", factorial(10), "incidence orders covered. PASS.")


if __name__ == "__main__":
    verify_structure()
    verify_incidence()
