"""Audit the high-order reduction, including equality and the next order."""
from collections import Counter
from groups import Group, factors, require


def check_high():
    counts = Counter()
    for n in range(2, 27):
        for ds in factors(n):
            counts["groups"] += 1
            g = Group(ds)
            for s in g.supports():
                result = g.last_ball(s)
                if result is None:
                    continue
                d, ball = result
                size = s.bit_count()
                k0 = max(7, (3 * n + size - 1) // size)
                for k in range(k0, k0 + 1 + int(k0 * size == 3 * n)):
                    counts["cases"] += 1
                    if 2 * d + 2 <= k:
                        counts["diameter"] += 1
                        continue
                    if 2 * d + 1 == k:
                        h = g.stabilizer(ball)
                        lifted = g.sumset(h, s)
                        if 2 * (n - ball.bit_count()) < lifted.bit_count():
                            counts["outer"] += 1
                            continue
                    require(k * size == 3 * n and g.triple_cosets(s, k, False),
                            ds, g.members(s), k, d)
                    counts["special"] += 1
    require(counts == Counter(groups=39, cases=114101, diameter=106347,
                              outer=7612, special=142), counts)
    print("High orders", dict(counts))


if __name__ == "__main__":
    check_high()
