"""Exact sign and root counts for the 3,654-vertex example. No numeric root solver."""
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path


def polynomial(p):
    """Expand the translation, reflection and remaining cosets."""
    h = (p - 1) // 2
    c = Counter()
    for j in range(p + 1):
        c[9 * comb(p - j, 2)] += comb(p, j) * 2**j
    for j in range(h + 1):
        c[3 * j] += p * 3**(p-h) * comb(h, j) * 2**(h-j)
    c[0] += (p * (p-1) - 1 - p) * 3**p
    return dict(c)


def by_blocks(p):
    """Count by adding a coordinate, then by adding a transposed pair."""
    dist = {(0, 0): 1}
    for _ in range(p):
        new = Counter()
        for (zero, fixed), count in dist.items():
            new[zero, fixed] += 2 * count
            new[zero + 1, fixed + 9 * zero] += count
        dist = new
    c = Counter()
    for (_, fixed), count in dist.items():
        c[fixed] += count
    assert sum(c.values()) == 3**p
    # An involution has one unpaired coordinate. Each transposed pair
    # has 9 local assignments, 3 of which have sum zero.
    w = {0: 3}
    for _ in range((p - 1) // 2):
        new = Counter()
        for fixed, count in w.items():
            new[fixed] += 6 * count
            new[fixed+3] += 3 * count
        w = new
    assert sum(w.values()) == 3**p
    for fixed, count in w.items():
        c[fixed] += p * count
    c[0] += (p * (p-1) - 1 - p) * 3**p
    return dict(c)


def scaled(c, a, b):
    """Return b^D P(-a/b). All signs are computed before division."""
    D = max(c)
    return sum(v * (-a)**j * b**(D-j) for j, v in c.items())


def runs(values):
    out = []
    for i, x in enumerate(values):
        assert x != 0, ("unexpected zero coefficient", i)
        sign = 1 if x > 0 else -1
        if not out or out[-1][1] != sign:
            out.append((i, sign))
    return out


def shift_at_one(c):
    """B(y) = P(-1-y), increasing degree."""
    B = [0] * (max(c)+1)
    for k, v in c.items():
        w = v * (-1)**k
        for j in range(k+1):
            B[j] += w
            w = w * (k-j) // (j+1)
    return B


def descartes(c):
    """Split the positive y-axis at 1/85 using integer polynomials."""
    B = shift_at_one(c)
    D = len(B)-1
    rb = runs(B)
    assert rb[-1] == (44, 1)
    # For j >= 44 all terms in the Taylor shift B(1/85+y) are positive.
    # Its low coefficients are evaluated from P instead, with scale 85^(D-j).
    R = [sum(v * (-1)**k * comb(k, j) * 86**(k-j) * 85**(D-k)
             for k, v in c.items() if k >= j) for j in range(44)]
    assert R[0] == scaled(c, 86, 85)
    rr = runs(R + [1])
    assert rr == [(0, -1), (4, 1)]
    # L(z) = [85(1+z)]^D B(z/[85(1+z)]).
    # Reverse its coefficients by substituting z=1/w and multiplying
    # by w^D. Horner recursion in 1+w uses only integer additions.
    stack, s = [], 1
    for v in reversed(B):
        stack.append(v*s)
        s *= 85
    V = [stack.pop()]
    while stack:
        V = [V[0]+stack.pop()] + [x+y for x, y in zip(V,V[1:])] + [V[-1]]
    L = V[::-1]
    assert L[0] == 85**D * B[0]
    assert L[-1] == scaled(c,86,85)
    assert sum(L) == scaled(c,171,170)
    rl = runs(L)
    assert rl == [(0, 1), (3305, -1)]
    print("B(y) final positive run starts at", rb[-1][0])
    print("Left interval, signs by starting exponent", rl)
    print("Right interval, signs by starting exponent", rr)


def check():
    p = 29
    c = polynomial(p)
    assert c == by_blocks(p)
    group = p*(p-1)*3**p
    D = 9*comb(p,2)
    assert max(c) == D and c[D] == 1
    assert sum(c.values()) == sum(i*v for i,v in c.items()) == group
    assert c[0] > 0 and scaled(c,1,1) > 0
    print("p =", p, " degree =", D, " nonzero coefficients =", len(c))
    print("Order of the group =", group)
    path = Path(__file__).with_name("coefficients_29.csv")
    lines = ["fixed_vertices,number_of_automorphisms"] + [
        f"{i},{c[i]}" for i in sorted(c)]
    assert path.read_text(encoding="utf-8").splitlines() == lines
    print("Two exact expansions and the coefficient table agree.")
    for a,b,floor in [(1013,1000,999),(86,85,-39),(101,100,0)]:
        v = Fraction(scaled(c,a,b), group * b**D)
        assert floor < v < floor+1
        print(f"x = -{a}/{b}   {floor} < P(x)/|G| < {floor+1}")
    # Integer isolating intervals of width 10^-12, ordered by increasing x.
    b = 10**12
    for a, sign in [(1012722809569, 1), (1010633973862, -1)]:
        assert scaled(c, a+1, b)*sign > 0 and scaled(c, a, b)*sign < 0
        print(f"Root in (-{a+1}/{b}, -{a}/{b})")
    descartes(c)
    # The transitive zero-free result in the paper excludes roots in (-1,0).
    print("Exactly two real zeros, both simple, by the analytic reduction and Descartes.")


if __name__ == "__main__":
    check()
