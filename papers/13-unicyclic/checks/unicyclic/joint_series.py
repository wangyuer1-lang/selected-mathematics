"""Verify the five families at all lengths, by exact integer recursions
on finite linear combinations of words with arbitrary positive zero runs.
"""

from collections import Counter
from math import gcd, comb
from functools import cache
from itertools import permutations
from arm_base import P, deg, inc, pick, ind
from sparse_rank import kernel, combine
from joint_base import data


def zero(m):
    Z = data()[m]
    V = list(kernel((i, pick(z, 1)) for i, z in enumerate(Z)))
    T = [combine(Z, x) for x in V]
    assert all(not pick(y, 2) and not pick(y, 1) for y in T)
    B = list(ind(pick(y) for y in T).values())
    assert len(B) == len(T)
    return B


def compact(i, x):
    a = []
    t = -1
    for j, b in enumerate(x):
        if i == j:
            t = len(a)
        if i == j or b or not a or a[-1] or t == len(a) - 1:
            a.append(b)
    return t, tuple(a)


def reduce_runs(V):
    F = {}
    for (j, x), c in V.items():
        w = compact(j, x)
        if w in F:
            assert F[w] == c
        F[w] = c
    return F


# O=-1 one or more zeros, Y(v)=30+v. k symbol >=0 literal
O = -1
Y = 30


def rev(x):
    return min(x, x[::-1])


def finalize(x):
    if x[0] >= Y:
        x = (1, x[0] - Y) + x[1:]
    elif x[-1] >= Y:
        x = x[:-1] + (x[-1] - Y, 1)
    return rev(x)


def encoded(i, x):
    return tuple(v + Y if j == i else O if v == 0 else v for j, v in enumerate(x))


def rows(F):
    C = [Counter() for _ in range(3)]
    for (i, x), v in F.items():
        y = encoded(i, x)
        for a in (0, 1):
            for b in (0, 1):
                z = (y[0] + a,) + y[1:-1] + (y[-1] + b,)
                C[a + b][finalize(z)] += v
    return C


def deriv(x):
    if x[0] == O:
        yield 0, x
        if len(x) > 1:
            yield 0, x[1:]
    else:
        if len(x) > 1:
            yield x[0], x[1:]


@cache
def prune_pattern(x):
    T = Counter()
    for z in (x, x[::-1]):
        for k, u in deriv(z):
            assert k < Y
            T[k + 1, finalize(u)] += 1
            if u[0] == O:
                T[k, finalize((1,) + u)] -= 1
                T[k, finalize((1,) + u[1:])] -= 1
            else:
                T[k, finalize((1 + u[0],) + u[1:])] -= 1
    for i, a in enumerate(x):
        if a >= Y:
            T[2, rev(x[:i] + (a - Y,) + x[i + 1 :])] += 1
            T[1, rev(x[:i] + (a - Y + 1,) + x[i + 1 :])] -= 1
    return tuple((k, x, v) for (k, x), v in T.items() if v)


def nxt(F):
    T = {}
    for x, v in F.items():
        for k, w, b in prune_pattern(x):
            if k not in T:
                T[k] = Counter()
            T[k][w] += v * b
    return {k: y for k, y in T.items() if any(y.values())}


def singleton(T):
    z = Counter()
    for x, c in T.items():
        if len(x) == 1:
            z[max(0, x[0])] += c
    return {k: t for k, t in z.items() if t}


def seqkey(x):
    return (len(x), sum(x), x)


# reduce list of sparse integer states
def insert(V, T):
    Z = Counter({x: c for x, c in V.items() if c})
    while Z:
        w = max(Z, key=seqkey)
        if w not in T:
            a = Z[w]
            if abs(a) > 1:
                g = gcd(*Z.values())
                if g != 1:
                    Z = Counter({x: c // g for x, c in Z.items()})
            T[w] = Z
            return Z
        Y = T[w]
        a, b = Z[w], Y[w]
        g = gcd(a, b)
        a //= g
        b //= g
        if b != 1:
            for x in Z:
                Z[x] *= b
        for x, c in Y.items():
            d = Z.get(x, 0) - a * c
            if d:
                Z[x] = d
            else:
                Z.pop(x, None)
    return None


def solve(T, delay=9):
    Q = T
    L = {}
    for i in range(100):
        if i <= delay:
            L = {}
        Z = []
        for D in Q:
            V = insert(D, L)
            if V:
                if i >= delay and singleton(V):
                    print("FAIL", i, singleton(V))
                    return False
                Z.append(V)
        print(
            "depth",
            i,
            len(Z),
            sum(len(z) for z in Z),
            len(L),
            max([0] + [max(abs(c).bit_length() for c in x.values()) for x in Z]),
            flush=True,
        )
        if not Z:
            return True
        Q = [y for z in Z for y in nxt(z).values()]


def inflate(P, m):
    T = {}
    for (i, x), c in P.items():
        gaps = [j for j, b in enumerate(x) if not b and j != i]
        assert 1 <= len(gaps) <= 3 and len(x) <= 9
        for lengths in deg(len(gaps), m - len(x)):
            y = list(x)
            j = i
            for q, b in reversed(list(zip(gaps, lengths))):
                y[q:q] = [0] * b
                j += b * (q < i)
            T[j, tuple(y)] = c
    return T


def overlap(V):
    # Double star on the left, count subdivided three-arm stars on the right.
    # An interior marker is needed on the right. Levels below are zero-based.
    ans = Counter()
    for (j, w), c in V.items():
        m = len(w)
        if j == m - 1 or not w[0]:
            continue
        for i in (1, 2):
            if j <= i:
                continue
            for b in range(1, w[1] + 1) if i == 1 else [0]:
                left = (w[0], b if i == 1 else w[1] + 1)
                countL = comb(w[i], b)
                prev = w[j - 1] + int(j > i + 1) - (b if j - 1 == i else 0)
                following = w[j + 1] + int(j < m - 2)
                ans[tuple(sorted(left))] += c * countL * prev * following
    return {y: c for y, c in ans.items() if c}


def minor(V):
    labels = [(1, 1), (1, 2), (1, 3), (1, 4), (2, 2)]
    return [[z.get(p, 0) for z in V] for p in labels]


def det(M):
    return sum(
        (-1) ** sum(j > k for i, j in enumerate(p) for k in p[i + 1 :])
        * M[0][p[0]]
        * M[1][p[1]]
        * M[2][p[2]]
        * M[3][p[3]]
        * M[4][p[4]]
        for p in permutations(range(5))
    )


def run():
    for m in range(2, 9):
        U = zero(m)
        assert len(U) == (0, 0, 2, 4, 5, 5, 5)[m - 2]
        B = [overlap(x) for x in U]
        assert len(ind(B)) == len(U)
        print("short dimension and intersection rank", m, len(U))
    U = zero(9)
    assert len(U) == 5
    F = [reduce_runs(z) for z in U]
    assert [inflate(z, 9) for z in F] == U
    print("patterns", [len(z) for z in F])
    assert [len(z) for z in F] == [72, 545, 749, 787, 72]
    for z in F:
        S = Counter()
        for (j, x), c in z.items():
            assert x[0] or j == 0
            assert x[-1] or j == len(x) - 1
            assert z[len(x) - 1 - j, x[::-1]] == c
            S[inc(x, j)] += c
        assert not any(S.values())
    assert solve([q for z in F for q in rows(z)])
    M = minor([overlap(z) for z in U])
    print("order nine intersection minor")
    for y in M:
        print(*y)
    assert det(M) == -80
    for m in range(10, 21):
        H = minor([overlap(inflate(z, m)) for z in F])
        for v, w in zip(H, M):
            v[3] -= (m - 9) * v[0]
            assert v == w
    print("column relation through length 20, determinant -80")
    print("PASS")


if __name__ == "__main__":
    run()
