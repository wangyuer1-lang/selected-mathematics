"""Independent checks of two cancellations in 01 with exact integer coefficients.

No linear projection tables or finite-field tree bases are imported.
The pruning recursion explicitly keeps the successive letter indices.
"""
from collections import Counter
from functools import cache


def graph(m, arm=-1):
    t = [set() for _ in range(m + (arm >= 0))]
    for i in range(m-1):
        t[i].add(i+1)
        t[i+1].add(i)
    if arm >= 0:
        t[arm].add(m)
        t[m].add(arm)
    return t


@cache
def prune(adj, weights):
    if len(adj) == 1:
        return {(weights[0],): 1}
    result = Counter()
    for i, nbr in enumerate(adj):
        if len(nbr) != 1:
            continue
        v, = nbr
        smaller = tuple(tuple(j-(j > i) for j in neighbors if j != i)
                        for k, neighbors in enumerate(adj) if k != i)
        for first in (0, 1):
            w = list(weights)
            w[v] += first
            a = w.pop(i) + 1-first
            for u, c in prune(smaller, tuple(w)).items():
                result[(a,)+u] += (-1)**first * c
    return {k: v for k, v in result.items() if v}


def joint(t, weights):
    return prune(tuple(tuple(sorted(s)) for s in t), weights)


def weighted_path_check():
    # x1 x2 x3 (x3-x1) sum_i (x_i^2 x_{i+1} - x_i x_{i+1}^2)
    coeff = Counter()
    for i in range(3):
        j = (i+1) % 3
        for k, a in ((i, 1), (j, -1)):
            for v, b in ((2, 1), (0, -1)):
                x = tuple(1+(i, j, k, v).count(q) for q in range(3))
                coeff[x] += a*b
    out = Counter()
    for x, c in coeff.items():
        assert c == coeff[x[::-1]]
        for u, v in joint(graph(3), x).items():
            out[u] += c*v
    assert any(coeff.values()) and not any(out.values())
    print('degree-seven path: nonzero polynomial, zero Lie recursion')


def model(m):
    B = Counter()
    for i in range(m):
        for v, sign in ((0, 1), (m-1, -1)):
            for j, direction in ((i+1, 1), (i-1, -1)):
                if 0 <= j < m:
                    B[i, tuple(sorted((0, m-1, v, j)))] += sign*direction
    for i in range(m-1):
        for j, sign in ((i+1, 1), (i, -1)):
            B[0, tuple(sorted((i, i+1, j, m-1)))] += sign
            B[m-1, tuple(sorted((i, i+1, j, 0)))] -= sign
    return {k: c for k, c in B.items() if c}


def deletion(t, u):
    """Sizes of the components when all are paths, or None otherwise."""
    out = []
    blocked = {u}
    for v in t[u]:
        order = [v]
        blocked.add(v)
        for i in order:
            if len(t[i] - {u}) > 2:
                return None
            for j in t[i] - blocked:
                order.append(j)
                blocked.add(j)
        out.append(len(order))
    return tuple(sorted(out))


def check(m):
    B = model(m)
    shear, result = Counter(), Counter()
    value = 0
    for (i, x), c in B.items():
        assert c == B[m-1-i, tuple(sorted(m-1-j for j in x))]
        shear[tuple(sorted(x+(i,)))] += c
        t = graph(m, i)
        weights = tuple(x.count(j) for j in range(m))+(1,)
        for u, v in joint(t, weights).items():
            result[u] += c*v
        for j in x+(m,):
            t[j].add(len(t))
            t.append({j})
        for j, s in enumerate(t):
            if len(s) == 4 and deletion(t, j) == (1, 1, 2, m+1):
                value += c
    assert not any(shear.values()) and not any(result.values())
    assert value == (0 if m == 2 else 2)
    print(m, len(B), sum(bool(v) for v in result.values()), value)
    prune.cache_clear()


if __name__ == '__main__':
    weighted_path_check()
    print('spine  model_terms  surviving_Lie_terms  selected_last_letter_coefficient')
    for length in range(2, 10):
        check(length)
    print('PASS')
