"""Integer verification of the examples in 03 and of the short-cycle argument in 06."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, prod


def directed(x, offsets):
    n = len(x)
    return sum(prod(x[(i+j) % n] for j in offsets) for i in range(n))


def moment(x, offsets):
    return directed(x, offsets) + directed(x, tuple(-j for j in offsets))


def four(p, q):
    # Integer Ramanujan sums for a prime power of exponent two
    # and for a product of distinct primes.
    def cp(t, d):
        return d-1 if t % d == 0 else -1

    a = [p*cp(j//p, p) if j % p == 0 else 0 for j in range(p*p*q)]
    b = [cp(j-1, p)*cp(j-1, q) for j in range(p*p*q)]
    n = len(a)
    left = {j for j in range(n) if n//gcd(j, n) == p*p}
    right = {j for j in range(n) if n//gcd(j, n) == p*q}
    # There is no zero-sum triple from both supports.
    for i in left:
        for j in right:
            assert (-i-j) % n not in left | right
    # The separate contributions have reflection axes.
    assert all(a[i] == a[-i] and b[i] == b[(2-i) % n] for i in range(n))
    return [u+v for u, v in zip(a, b)]


def orientation(x, k):
    j = (0,)*(k-1)+(1,)
    a = directed(x, j)-directed(x, tuple(-t for t in j))
    assert a
    return a


def pair(a, b, k, h, shift):
    m, n = len(a), len(b)
    assert gcd(m, n) == 1
    x = [shift+a[i % m]+b[i % n] for i in range(m*n)]
    y = [shift+a[i % m]+b[-i % n] for i in range(m*n)]
    assert min(x) >= 0 and Counter(x) == Counter(y)
    j = (0,)*(k+h-2)+(1, 1)
    left, right = moment(x, j), moment(y, j)
    # The leading difference must choose one of the two final factors
    # from each component, and k-1 of the preceding factors from a.
    from math import comb
    assert left-right == 2*comb(k+h-2, k-1)*orientation(a, k)*orientation(b, h)
    print('period', m*n, 'first_order', k+h, 'shift', shift,
          'two_offsets', left, right, 'difference', left-right)
    return x, y


def short_period_twelve():
    # All ordered entries in these finite ranges test the last part of 06.
    # An asymmetric pair of components must differ in adjacent unordered pairs.
    def symmetric(v):
        return any(all(x == v[(i-j) % len(v)] for j, x in enumerate(v))
                   for i in range(len(v)))

    def adj(v):
        return Counter(tuple(sorted((v[i-1], x))) for i, x in enumerate(v))

    count = 0
    for a in product(range(4), repeat=3):
        for u, v in product(range(-3, 4), repeat=2):
            b = (u, v, -u, -v)
            x = [a[i % 3]+b[i % 4] for i in range(12)]
            y = [a[i % 3]+b[-i % 4] for i in range(12)]
            assert (adj(x) == adj(y)) == (symmetric(a) or symmetric(b))
            count += 1
    print('period_12_adjacency_pairs', count)


if __name__ == '__main__':
    x, y = pair([0, 1, 3], [0, 1, 2, 4, 7], 3, 3, 0)
    assert sum(x) == sum(y) == 62
    assert [moment(a, (0, 0, 0, 0, 1, 1)) for a in (x, y)] == [723726, 716382]
    count = 0
    for k in range(1, 6):
        for tail in combinations_with_replacement(range(15), k-1):
            assert moment(x, (0,)+tail) == moment(y, (0,)+tail)
            count += 1
    print('period_15_all_normalized_checks_through_5', count)
    pair(four(3, 5), [0, 1, 3, 0, 0, 0, 0], 4, 3, 8)
    pair(four(3, 5), four(7, 11), 4, 4, 25)
    R = [2, 1, -1, -2, -1, 1]
    D = [R[i]+2*R[i-1] for i in range(6)]
    for k in range(1, 6):
        for tail in combinations_with_replacement(range(6), k-1):
            assert directed(D, (0,)+tail) == directed(D, (0,)+tuple(-t for t in tail))
    pair(D, four(5, 7), 6, 4, 17)
    short_period_twelve()
    print('PASS')
