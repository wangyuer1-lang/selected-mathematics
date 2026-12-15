"""Direct transfers for the common two-state classes and the ordered test.
Separate checks of short factors, triples and the leading coefficient.
Python 3.10+ standard library, no random sampling.
"""

from itertools import combinations
from collections import Counter
from functools import reduce
from hashlib import sha256


def mul(A, B):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*B)) for row in A)


def trace(M):
    return sum(row[i] for i, row in enumerate(M))


def diag(v):
    return tuple(tuple(x if i == j else 0 for j in range(len(v))) for i, x in enumerate(v))


def pair(h, K):
    A = mul(diag(h), K)
    B = mul(diag([sum(x * y for x, y in zip(row, h)) for row in K]), A)
    return A, B


def tr_word(w, ab):
    return trace(reduce(mul, (ab[c == "b"] for c in w)))


K = ((3, 2, 1), (2, 2, 1), (1, 1, 1))
R = ((2, 1), (1, 1))


def sub(w, a, b):
    return "".join(a if x == "a" else b for x in w)


def generate(t):
    parts = ["aab"]
    for d in range(t):
        parts = [sub(w, *ab) for w in parts for ab in [("aab", "aba"), ("aba", "aab")]]
    return [sub(w, "aabab", "baaba") for w in parts]


def hist(w, k):
    x = w + w
    return Counter(x[i : i + k] for i in range(len(w)))


def autocorr(w):
    return tuple(
        sum(x == "b" and y == "b" for x, y in zip(w, w[i:] + w[:i])) for i in range(len(w))
    )


def tri(w, k):
    x = w + w
    return Counter(
        j
        for i in range(len(w))
        if x[i] == x[i + k - 1] == "b"
        for j in range(1, k - 1)
        if x[i + j] == "b"
    )


def mismatch(s, t):
    lo, hi = 1, len(s)
    while lo < hi:
        m = (lo + hi) // 2
        if hist(s, m) == hist(t, m):
            lo = m + 1
        else:
            hi = m
    return lo


def kernel(k):
    # r^T R^j diag(r) R^(k-1-j) r
    v = [(3, 2)]
    for _ in range(k - 1):
        x, y = v[-1]
        v.append((2 * x + y, x + y))
    return [3 * a * c + 2 * b * d for (a, b), (c, d) in zip(v, v[::-1])]


def transfer(w, n):
    # Trace over the three colours with polynomial vertex weights and linear leaf contributions.
    total = [0] * (n + 1)
    for start in range(3):
        f = [[0] * (n + 1) for _ in range(3)]
        f[start][0] = 1
        for letter in w:
            new = [[0] * (n + 1) for _ in range(3)]
            for i, row in enumerate(f):
                for d, weight in ((0, 1), (1, -2)) if i == 2 else ((1, 1),):
                    for t, value in (
                        ((0, 1), (1, (3, 2, 0)[i])) if letter == "b" else ((0, 1),)
                    ):
                        if not value:
                            continue
                        for j in range(3):
                            co = weight * value * K[i][j]
                            v = new[j]
                            for b in range(n + 1 - d - t):
                                v[b + d + t] += co * row[b]
            f = new
        total = [v + x for v, x in zip(total, f[start])]
    return total


def check(t):
    W = generate(t)
    assert len(W) == len(set(W)) == 2**t
    assert all(len(w) == 15 * 3**t and w.count("b") == 6 * 3**t for w in W)
    assert len({autocorr(w) for w in W}) == 1
    A = pair((17, 29), ((11, 3), (3, 7)))
    L = pair((7, 7, 1), K)
    assert len({tr_word(w, A) for w in W}) == 1
    assert len({tr_word(w, L) for w in W}) == 2**t
    diffs = {}
    for s, u in combinations(W, 2):
        k = mismatch(s, u)
        assert hist(s, k - 1) == hist(u, k - 1) and hist(s, k) != hist(u, k)
        a = tri(s, k)
        a.subtract(tri(u, k))
        z = sum(a[j] * v for j, v in enumerate(kernel(k)))
        assert sum(a.values()) == 0 and z % 7
        diffs[s, u] = k, z
    trunc = max(k + 3 for k, _ in diffs.values())
    polynomials = {w: transfer(w, trunc) for w in W}
    for (s, u), (k, z) in diffs.items():
        f, g = polynomials[s], polynomials[u]
        assert f[: k + 3] == g[: k + 3]
        assert f[k + 3] - g[k + 3] == z
    print(
        "round",
        t,
        "graphs",
        len(W),
        "vertices",
        len(W[0]) + W[0].count("b"),
        "leading degrees",
        sorted({k + 3 for k, _ in diffs.values()}),
    )
    if t == 1:
        print("First coefficient difference", next(iter(diffs.values()))[1])
        print("L values", *[tr_word(w, L) for w in W])


def fast(K, h, rounds):
    # Apply the last substitution first to the matrices.
    def block(ab):
        return tuple(reduce(mul, (ab[x == "b"] for x in w)) for w in ("aabab", "baaba"))

    def step(ab):
        a, b = ab
        return mul(mul(a, a), b), mul(mul(a, b), a)

    todo = [block(pair(h, K))]
    for i in range(rounds):
        next_layer = []
        for p in todo:
            u, v = step(p)
            next_layer.extend(((u, v), (v, u)))
        todo = next_layer
        yield [tr_word("aab", p) for p in todo]


def valuation(n):
    assert n
    low = 0
    hi = 1
    while n % 7**hi == 0:
        hi *= 2
    while hi > low + 1:
        mid = (low + hi) // 2
        if n % 7**mid:
            hi = mid
        else:
            low = mid
    return low


def large():
    for t, (x, y) in enumerate(
        zip(fast(K, [7, 7, 1], 6), fast(((11, 3), (3, 7)), [17, 29], 6)), 1
    ):
        assert len(set(x)) == 2**t and len(set(y)) == 1
        values = Counter(valuation(v - w) for v, w in combinations(x, 2))
        d = 25
        for j in range(t):
            assert values[d] == 2 ** (2 * t - j - 2)
            d = 3 * d - 5
        print("Valuations", sorted(values.items()))
        h = sha256()
        for n in sorted(x):
            h.update(n.to_bytes((n.bit_length() + 7) // 8, "big"))
        print("Integer check", t, len(x), min(x).bit_length(), h.hexdigest()[:20])
        if t <= 3:
            assert set(x) == {tr_word(w, pair((7, 7, 1), K)) for w in generate(t)}


if __name__ == "__main__":
    for t in (1, 2, 3):
        check(t)
    large()
    print("PASS: word correlations, leading terms and exact transfer evaluations")
