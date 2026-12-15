"""Finite proof for 04_ShortCycles. Standard library, Python 3.10+.
The symbols 0,1,... are distinct rooted types, of arbitrary orders.
All polynomial identities are compared coefficient by coefficient.
"""
from collections import Counter, defaultdict
from itertools import permutations, combinations, combinations_with_replacement, groupby
from functools import lru_cache


def require(ok, witness):
    if not ok:
        raise ArithmeticError(witness)


def partitions(n, w=(0,)):
    # Give each new type the next integer at its first appearance.
    if len(w) == n:
        yield w
    else:
        for a in range(max(w) + 2):
            yield from partitions(n, w + (a,))


def canonical(w):
    return min(x[i:] + x[:i] for x in (w, w[::-1]) for i in range(len(x)))


def pair(a, b):
    return (a, b) if a <= b else (b, a)


def edge_runs(w):
    z = tuple(pair(x, w[i-1]) for i, x in enumerate(w))
    if len(set(z)) == 1:
        return ((z[0], len(z)),)
    k = next(i for i, x in enumerate(z) if x != z[i-1])
    return tuple(sorted((p, len(list(run))) for p, run in groupby(z[k:] + z[:k])))


def triples(w, j):
    return Counter(pair(w[i-1], w[(i+1) % len(w)])
                   for i, x in enumerate(w) if x == j)


def eliminate_triples(u, v):
    equal = True
    for j in sorted(set(u)):
        a, b = triples(u, j), triples(v, j)
        if a == b:
            continue
        equal = False
        pos, neg = a-b, b-a
        changes = list(pos.elements()) + list(neg.elements())
        if any(j in p for p in changes):
            return 'incident'
        if sum(pos.values()) == 2 and sum(p == q for p, q in changes) <= 1:
            return 'switch'
    if not equal:
        return verify_six(u, v)
    return None


# A polynomial is a dictionary mapping sorted monomials to integers.
def plus(*polys):
    r = Counter()
    for p in polys:
        r.update(p)
    return {m: v for m, v in r.items() if v}


def neg(p):
    return {m: -v for m, v in p.items()}


def mul(*polys):
    r = {(): 1}
    for p in polys:
        t = Counter()
        for m, a in r.items():
            for k, b in p.items():
                t[tuple(sorted(m+k))] += a*b
        r = {m: c for m, c in t.items() if c}
    return r


def verify_six(u, v):
    # For these comparisons the distance-3 difference has a factor x_a-x_b.
    # Its other linear factor must be zero. On that hyperplane the distance-2
    # difference becomes a nonzero product of two differences of distinct types.
    require(len(set(u)) == 6, ("unexpected triples", u, v))
    diffs, extra = forms(6)
    def delta(h):
        def q(w):
            return dict(Counter(pair(x,w[i-h]) for i,x in enumerate(w)))
        return plus(q(u), neg(q(v)))
    second, third = delta(2), delta(3)
    require(third, ("missing distance-3 test", u, v))
    for d in diffs:
        for f in extra:
            if normalized(mul(d, f)) != normalized(third):
                continue
            if verify_product(f, second, diffs, 2):
                return 'six'
    raise ArithmeticError(("unresolved six-type comparison", u, v))


def moments(w):
    v = w + w
    return (dict(Counter(pair(x, v[i+3]) for i, x in enumerate(w))),
            dict(Counter(tuple(sorted((x, v[i+h], v[i+3])))
                         for i, x in enumerate(w) for h in (1, 2))))


def normalized(p):
    from math import gcd
    if not p:
        return ()
    a = gcd(*p.values()) * (1 if p[min(p)] > 0 else -1)
    return tuple(sorted((m, b//a) for m, b in p.items()))


def sub(p, i, expr):
    return plus(*(mul({(): a}, *(expr if j == i else {(j,): 1} for j in m))
                  for m, a in p.items()))


@lru_cache(None)
def forms(r):
    x = [{(i,): 1} for i in range(r)]
    diffs = [plus(a, neg(b)) for a, b in combinations(x, 2)]
    sums = [plus(a, b) for a, b in combinations_with_replacement(x, 2)]
    extra = sorted({normalized(plus(a, neg(b))) for a, b in combinations(sums, 2)}
                   - {normalized(d) for d in diffs})
    return diffs, list(map(dict, extra))


def verify_product(f, polynomial, diffs, degree):
    # On f=0 solve for a variable with coefficient +/-1.
    for (i,), a in sorted(f.items()):
        if abs(a) != 1:
            continue
        expr = {m: -b*a for m, b in f.items() if m != (i,)}
        require(not sub(f, i, expr), ('bad substitution', f))
        target = normalized(sub(polynomial, i, expr))
        if not target:
            return False
        choices = [sub(p, i, expr) for p in diffs]
        return any(normalized(mul(*triple)) == target
                   for triple in combinations_with_replacement(choices, degree))
    return False


def verify_moments(u, v):
    d, c = moments(u)
    e, b = moments(v)
    quadratic, cubic = plus(d, neg(e)), plus(c, neg(b))
    # Fast exact check for the difference of two pairings.
    pos, minus = Counter(d)-Counter(e), Counter(e)-Counter(d)
    if sum(pos.values()) == 2:
        (a, b), (s, t) = pos.elements()
        for i, j in ((s, t), (t, s)):
            x = plus({(a,): 1}, {(i,): -1})
            y = plus({(b,): 1}, {(j,): -1})
            if x and y and mul(x, y) == quadratic:
                return 'quadratic'
    require(len(set(u)) <= 4, ('large unresolved alphabet', u, v))
    diffs, extra = forms(len(set(u)))
    target = normalized(quadratic)
    require(target, ('zero quadratic', u, v))
    for a, b in combinations_with_replacement(diffs + extra, 2):
        if normalized(mul(a, b)) != target:
            continue
        if all(f in diffs or verify_product(f, cubic, diffs, 3) for f in (a, b)):
            return 'cubic'
    raise ArithmeticError(('unresolved moments', u, v, quadratic, cubic))


def three_color_value(w):
    # Each symbol is the length of a pendant path (0, 1 or 2 edges).
    h = [(1,1,1)]
    for _ in range(2):
        h.append(tuple(sum((1+max(i,j))*h[-1][j] for j in range(3)) for i in range(3)))
    require(h[2] == (47,53,66), 'path factors')
    m = [[int(i == j) for j in range(3)] for i in range(3)]
    for d in w:
        m = [[sum(row[k] * h[int(d)][k] * (1 + max(k, j)) for k in range(3))
              for j in range(3)] for row in m]
    return sum(m[i][i] for i in range(3))


def example():
    u, v = "000120011001", "000110012001"
    require(canonical(u) != canonical(v), "example is dihedrally equal")
    require(edge_runs(u) == edge_runs(v), "edge runs")
    require(all(triples(u, j) == triples(v, j) for j in '012'), "triples")
    for j in '01':
        require(canonical(u.replace('2', j)) == canonical(v.replace('2', j)),
                "recoloring")
    x, y = map(three_color_value, (u, v))
    require((x,y) == (6553167490027966,6553167556133038), "color values")
    print("12-cycle example", x, y, "absolute difference", abs(y-x))


def main():
    print("g  partitions   >=3 types   pairs   incident   switch    six   quadratic   cubic")
    for n in range(3, 9):
        counts, groups = Counter(), defaultdict(set)
        for w in partitions(n):
            counts['all'] += 1
            if len(set(w)) < 3:
                continue      # covered by the binary theorem of 01_Cycle
            counts['ternary+'] += 1
            # Enumerate ALL labelings. Independently renaming the two
            # words in a comparison could lose a nontrivial alignment.
            for p in permutations(range(1+max(w))):
                t = tuple(p[h] for h in w)
                if canonical(t) == t:
                    groups[edge_runs(t)].add(t)
        for ws in groups.values():
            for u, v in combinations(sorted(ws), 2):
                counts['pairs'] += 1
                step = eliminate_triples(u, v) or verify_moments(u, v)
                counts[step] += 1
        keys = ['all', 'ternary+', 'pairs', 'incident', 'switch', 'six', 'quadratic', 'cubic']
        print(n, *(str(counts[j]).rjust(k) for j, k in zip(keys, (11,11,7,10,8,6,11,7))))
    print('No unresolved comparison.')
    example()


if __name__ == "__main__":
    main()
