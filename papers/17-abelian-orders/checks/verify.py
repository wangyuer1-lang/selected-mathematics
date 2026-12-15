"""Exact checks for reconstruction orders. No third-party packages."""
from itertools import combinations_with_replacement
from math import prod
from functools import lru_cache


def orientations(a, offsets):
    n = len(a)
    return sum(prod(a[(b+s*j) % n] for j in offsets)
               for b in range(n) for s in (1, -1))


def delta(n, j):
    return int(j % n == n-1) - int(j % n == 1)


def direct():
    # Each component has a non-real triple. Use C_15 as C_3 x C_5.
    f = [2+delta(3, j)+delta(5, j) for j in range(15)]
    g = [2+delta(3, j)+delta(5, -j) for j in range(15)]
    tested = 0
    for k in range(1, 7):
        # Translation of all offsets fixes the first to zero.
        for tail in combinations_with_replacement(range(15), k-1):
            word = (0,) + tail
            tested += 1
            a, b = orientations(f, word), orientations(g, word)
            if a != b:
                assert k == 6
                print("PASS: C_15,", tested, "lists through first difference", word, a, b)
                return
    raise AssertionError("no direct difference")


@lru_cache(None)
def private(p, q):
    # Shortest sums of primitive frequencies with the private coordinate zero.
    steps = [(i, j) for i in range(1, p) for j in range(1, q)]
    layer, dist = {(0, 0)}, {0: 0}
    for length in range(1, p*q+1):
        layer = {((a+c) % p, (b+d) % q) for a, b in layer for c, d in steps}
        for i, j in layer:
            if j == 0:
                dist.setdefault(i, length)
        if len(dist) == p:
            return dist
    raise AssertionError("incomplete residue search")


def first(p, qs):
    # Class zero must have nonzero p-sum. Each other class cancels it on one axis.
    return min(private(p, qs[0])[a] + sum(private(p, q)[-a % p] for q in qs[1:])
               for a in range(1, p))


def rank_examples():
    for p in [2, 3, 5, 7]:
        qs = [q for q in (3,5,7,11,13,17,19,23,29,31) if q != p]
        for r in range(1, 9):
            assert first(p, qs[:r+1]) == (3 if p == 2 else 2)*(r+1)
    assert first(2, (3,5)) + first(7, (11,13)) == 10

    def R(p, j):
        return p * int(j % p == 0) - 1

    X = [(-1)**j*(R(3,j+1)-R(3,j-1)+R(5,j)) for j in range(30)]
    Y = [R(7,j+1)*R(11,j)+R(7,j)*R(13,j) for j in range(1001)]
    assert sum(X) == sum(Y) == 0 and min(X) + min(Y) + 200 >= 0
    assert all(Y != Y[j::-1]+Y[:j:-1] for j in range(len(Y)))
    # Directly rule out the two global orientations on the smaller factors.
    assert all(X != X[j::-1]+X[:j:-1] for j in range(len(X)))
    print("PASS: 32 private-factor examples and the order-ten construction on C_30030")


# Exact arithmetic in Z[t]/(t^4+1), where t = exp(pi i / 4).
def t(i):
    return tuple((1 if i % 8 < 4 else -1)*int(j == i % 4) for j in range(4))


one = t(0)


def plus(u, v):
    return tuple(a+b for a, b in zip(u, v))


def scale(a, u):
    return tuple(a*b for b in u)


@lru_cache(None)
def times(u, v):
    h = [0]*4
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            h[(i+j) % 4] += (-1 if i+j >= 4 else 1)*a*b
    return tuple(h)


def bar(x):
    a, b, c, d = x
    return (a, -d, -c, -b)


def first_real_difference(n, m):
    # Each letter is (long coordinate, short bit mask, coefficient in f, coefficient in g).
    L = [(0, 1 << i, one, one) for i in range(m)]
    if n == 4:
        u = plus(one, scale(2, t(2)))
        a, b = (u, u) if m else (scale(5, one), plus(scale(3, one), scale(4, t(2))))
        L.extend([(1,0,a,b),(3,0,bar(a),bar(b))])
        if m:
            w = times(u,t(2))
            for i, c in ((1,w),(3,bar(w))):
                L.append((i, (1 << m)-1, c, scale(-1,c)))
    else:
        for i in (1,3,5,7):
            c = times(plus(one,t(i)), plus(one,scale(2,t(2*i))))
            L.append((i,0,c,c))
        L.append((4,(1 << m)-1,one,scale(-1,one)))
    layer = {(0,0,one,one)}
    for k in range(1, m+6):
        layer = {((i+j) % n, a^b, times(x,u), times(y,v))
                 for i,a,x,y in layer for j,b,u,v in L}
        if any(i == a == 0 and plus(x,bar(x)) != plus(y,bar(y))
               for i,a,x,y in layer):
            return k
    raise AssertionError("no difference")


if __name__ == "__main__":
    rank_examples()
    for m in range(5):
        assert first_real_difference(4, m) == m+4
        assert first_real_difference(8, m) == m+5
    print("PASS: ten binary groups with one long axis, exact cyclotomic products")
    direct()
