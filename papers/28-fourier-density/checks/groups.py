"""Finite abelian groups in invariant-factor form. No third-party packages."""
from functools import lru_cache
from itertools import combinations, product
from math import prod


def factors(order, divisor=1):
    if order == 1:
        yield ()
        return
    for d in range(max(2, divisor), order + 1, divisor):
        if order % d == 0:
            for tail in factors(order // d, d):
                yield (d,) + tail


def require(condition, *evidence):
    if not condition:
        raise AssertionError(evidence)


class Group:
    """A group element is an index. A subset is an integer bit mask."""
    def __init__(self, ds):
        self.ds = ds
        self.n = prod(ds)
        self.full = (1 << self.n) - 1
        elements = list(product(*(range(d) for d in ds)))
        index = {x: i for i, x in enumerate(elements)}
        self.add = [
            [index[tuple((a + b) % d for a, b, d in zip(x, y, ds))]
             for y in elements] for x in elements]
        self.inv = [r.index(0) for r in self.add]
        n, add = self.n, self.add

        @lru_cache(None)
        def members(mask):
            return tuple(i for i in range(n) if mask & (1 << i))

        @lru_cache(None)
        def shift(mask, x):
            return sum(1 << add[x][y] for y in members(mask))

        self.members = members
        self.shift = shift

    def sumset(self, a, b):
        out = 0
        for x in self.members(b):
            out |= self.shift(a, x)
        return out

    def stabilizer(self, mask):
        return sum(1 << x for x in range(self.n) if self.shift(mask, x) == mask)

    def last_ball(self, s):
        """Return diameter and ball of radius d-1, or None for nongenerators."""
        ball, d = 1, 0
        while ball != self.full:
            old = ball
            ball = self.sumset(old, s)
            d += 1
            if ball == old:
                return None
        return d, old

    def supports(self, size=None):
        if size is not None:
            for missing in combinations(range(1, self.n), self.n - size):
                if all(self.inv[i] in missing for i in missing):
                    yield self.full - sum(1 << i for i in missing)
            return
        pairs = [(1 << i) | (1 << self.inv[i])
                 for i in range(1, self.n) if i <= self.inv[i]]
        for selection in range(1 << len(pairs)):
            s = 1
            for j, mask in enumerate(pairs):
                if (selection >> j) & 1:
                    s |= mask
            yield s

    def triple_cosets(self, s, k, nontrivial):
        h = self.stabilizer(s)
        if h.bit_count() * k != self.n or (nontrivial and h == 1):
            return False
        if (s & ~h) == 0:
            return False
        x = self.members(s & ~h)[0]
        return (h | self.shift(h, x) | self.shift(h, self.inv[x])) == s
