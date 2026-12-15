"""Check the order-73 example directly from the displayed quartic relation.

No files are read.  A line is stored as the unordered set of its 73 points.
This proves the size of one orbit.  It cannot exclude additional orbits.
"""

from math import prod

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled")

Q = 73
N = Q**4 - 1
PRIMES = (2, 3, 5, 13, 37, 41)
R = prod(PRIMES)
D = N // (Q - 1)
ONE = (1, 0, 0, 0)
TAU = (0, 1, 0, 0)
RELATION = (20, 53, 23, 24)
THETA = (0, 14, 20, 1)
INITIAL = 451424


def multiply(x, y):
    a = [0] * 7
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            a[i + j] += xi * yj
    for i in (6, 5, 4):
        for j, c in enumerate(RELATION):
            a[i - 4 + j] += a[i] * c
    return tuple(c % Q for c in a[:4])


def power(x, n):
    assert n >= 0
    v = ONE
    while n:
        if n % 2:
            v = multiply(v, x)
        x = multiply(x, x)
        n //= 2
    return v


def line(b, theta):
    start = multiply(b, theta)
    return frozenset(tuple((x + i * y) % Q for x, y in zip(start, b))
                     for i in range(Q))


def run():
    # All prime divisors are needed for the order test.
    n = N
    for ell in PRIMES:
        assert all(ell % i for i in range(2, ell))
        assert n % ell == 0
        while n % ell == 0:
            n //= ell
    assert n == 1 and N == 28398240 and R == 591630 and D == 394420
    assert power(TAU, N) == ONE
    tests = tuple(power(TAU, N // ell) for ell in PRIMES)
    assert tests == ((72, 0, 0, 0), (64, 0, 0, 0), (45, 56, 17, 14),
                     (12, 19, 28, 33), (31, 2, 71, 22), (1, 61, 8, 66))
    assert all(x != ONE for x in tests)
    assert power(THETA, Q**2) != THETA
    b = power(TAU, INITIAL)
    assert b == (20, 48, 4, 28) and multiply(b, THETA) == (2, 32, 48, 13)
    example = line(b, THETA)
    assert len(example) == Q
    counts = [0] * len(PRIMES)
    for x in example:
        for i, ell in enumerate(PRIMES):
            if power(x, N // ell) == ONE:
                counts[i] += 1
                break
        else:
            raise AssertionError(("primitive point", x))
    assert counts == [44, 16, 4, 6, 2, 1]
    # Recover the four normalised exponent pairs without using a log table in K.
    ground = {power(TAU, k * D): k * D for k in range(Q - 1)}
    assert len(ground) == Q - 1 and all(not any(x[1:]) for x in ground)
    theta, z = THETA, INITIAL
    pairs = []
    orbit = set()
    for j in range(4):
        pairs.append((*theta[1:], z))
        # Enumerate actual point sets using the unnormalised Frobenius images.
        x = power(THETA, Q**j)
        for i in range(N // R):
            step = power(TAU, (Q**j * INITIAL + i * R) % N)
            assert step not in ground
            pts = line(step, x)
            assert len(pts) == Q and pts not in orbit
            orbit.add(pts)
        y = power(theta, Q)
        a = next(k for k in reversed(y[1:]) if k)
        inv = pow(a, -1, Q)
        theta = (0,) + tuple(k * inv % Q for k in y[1:])
        z = (Q * z + ground[(a, 0, 0, 0)]) % R
    assert (theta, z) == (THETA, INITIAL)
    assert pairs == [(14, 20, 1, 451424), (70, 36, 1, 19882),
                     (23, 33, 1, 465336), (60, 54, 1, 49408)]
    assert len(orbit) == 192 and example in orbit
    print("PASS. q=73. First hits", counts, "Orbit of the example", len(orbit),
          "distinct lines, no translates.")


if __name__ == "__main__":
    run()
