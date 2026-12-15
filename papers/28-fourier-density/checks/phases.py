"""Cyclic boundary tests, controlled phase grids, and exact integer examples."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement as multisets, product
from math import lcm, prod
from groups import require


def cyclic(k, h, p):
    n = k * h
    reps = tuple(a for a in range(1, n // 2 + 1) if a % k in (0, 1, k - 1))
    support = sorted(set(reps) | {n - a for a in reps})
    require(len(support) + 1 == 3 * h, k, h)
    rows = set()
    for j in range(1, k + 1):
        for t in multisets(support, j):
            if sum(t) % n:
                continue
            row = tuple((t.count(a) - (t.count(n-a) if 2*a != n else 0)) % p for a in reps)
            rows.add(min(row, tuple((-x) % p for x in row)))
    rows = sorted(rows)
    modulus = lcm(n, p)

    def orbit(z):
        return min(tuple((sign * t * (modulus // p) + i * a * (modulus // n)) % modulus
                         for t, a in zip(z, reps))
                   for i in range(n) for sign in (-1, 1))

    def cosid(x):
        return min(x % p, (-x) % p)

    def signature(z):
        return tuple(cosid(sum(a * b for a, b in zip(z, row))) for row in rows)

    def prediction(z):
        phase = {0: 0}
        for a, t in zip(reps, z):
            phase[a], phase[-a % n] = t, (-t) % p
        c = 2 * phase[1] % p
        chi = [(2 * phase[1 + i*k] - c) % p for i in range(h)]
        if any((chi[(i+j) % h] - chi[i] - chi[j]) % p
               for i in range(h) for j in range(h)):
            return None
        if (k * c - chi[1]) % p == 0:
            return None
        w = tuple((chi[a // k] - t) % p if a % k == 0 else t for a, t in zip(reps, z))
        if w == z:
            return None
        # The explicit extra entry has k-1 copies of 1, plus 1-k-j and j.
        j = next(a for a, b, c0 in zip(reps, z, w) if b != c0)
        base = (k - 1) * phase[1] + phase[(1 - k - j) % n]
        require(cosid(base + phase[j]) != cosid(base + chi[j // k] - phase[j]),
                k, h, z, w, j)
        return w

    buckets = defaultdict(set)
    partners = {}
    for z in product(*(range(p) if 2 * a < n else (0, p // 2) for a in reps)):
        key, ob = signature(z), orbit(z)
        buckets[key].add(ob)
        w = prediction(z)
        if w is not None:
            require(signature(w) == key and orbit(w) != ob, k, h, z)
            partners[ob] = orbit(w)
    for fibre in buckets.values():
        require(len(fibre) in (1, 2), k, h, fibre)
        for ob in fibre:
            require((len(fibre) == 2) == (ob in partners), k, h, ob)
    counts = Counter(map(len, buckets.values()))
    print(f"k={k} |K|={h} phase_order={p} single={counts[1]} double={counts[2]}")
    return counts


def check_cyclic():
    total = Counter()
    for k, h, p in [(7, 2, 8), (8, 2, 8), (9, 2, 8), (10, 2, 8),
                    (7, 3, 6), (8, 3, 6), (9, 3, 6), (7, 4, 4), (8, 4, 4)]:
        total.update(cyclic(k, h, p))
    require(total == Counter({1: 1072, 2: 64}), total)
    print("Cyclic fibre totals", dict(total))


def check_integer():
    def entry(f, offsets):
        return sum(f[i] * prod(f[(i + e * a) % len(f)] for a in offsets)
                   for i in range(len(f)) for e in (-1, 1))

    for k, p, c, target in [(4, (1, 2, -1, -2), 3, (14568, 14376)),
                            (6, (-3, -2, 1, 3, 2, -1), 4, (5107840, 5110720))]:
        f, g = [tuple(c + p[i // 2] + sign * (-1)**i for i in range(2*k))
                for sign in (1, -1)]
        tested = 0
        for j in range(1, k + 1):
            for a in multisets(range(2*k), j-1):
                require(entry(f, a) == entry(g, a), f, g, a)
                tested += 1
        values = tuple(entry(x, (0,) * (k - 1) + (1,)) for x in (f, g))
        require(values == target, k, values)
        print(f"Integer k={k} entries={tested} L={values}")
        print("  f+ =", f)
        print("  f- =", g)


if __name__ == "__main__":
    check_cyclic()
    check_integer()
