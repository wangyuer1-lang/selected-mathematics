"""At critical density on groups of order <=16, use phases in {1,i,-1,-i}."""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from operator import xor
import numpy as np

from groups import Group, factors, require


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def binary(g, s, k):
    # In an elementary 2-group all Fourier values are real. With fixed
    # magnitudes the measurement equations are binary linear equations.
    # Duplicate elements cancel. With binary invariant factors the element
    # indexing in Group makes addition equal to bitwise exclusive-or.
    pos = g.members(s - 1)
    rows = (sum(1 << x for x in t)
            for l in range(3, k + 1) for t in combinations(pos, l)
            if not reduce(xor, t))
    require(rank(rows) == len(pos) - len(g.ds), g.ds, pos, k)
    return (1 << len(pos)), 0


def doubled_phase_is_character(g, reps, z):
    # Conjugation preserves a translation class precisely when the square
    # of the phase extends to a character. Propagate it along all edges.
    values = {0: 0}
    queue = [0]
    edge = [(a, 2 * int(z[i]) % 4) for i, a in enumerate(reps)]
    for x in queue:
        for a, step in edge:
            y, expected = g.add[x][a], (values[x] + step) % 4
            if y in values:
                if values[y] != expected:
                    return False
            else:
                values[y] = expected
                queue.append(y)
    require(len(values) == g.n, g.ds, reps)
    return True


def fourth_roots(g, s, k, special):
    pos = g.members(s - 1)
    reps = tuple(a for a in pos if a <= g.inv[a])
    rows = set()
    for l in range(3, k + 1):
        for t in combinations_with_replacement(pos, l):
            y = 0
            for a in t:
                y = g.add[y][a]
            if y == 0:
                rows.add(tuple(t.count(a) - (t.count(g.inv[a]) if a != g.inv[a] else 0)
                               for a in reps))
    # Magnitudes and the coefficient at 0 are fixed. Equality of real parts
    # of fourth roots is exactly equality of min(exponent, -exponent mod 4).
    mat = np.array(sorted(rows), dtype=np.int16).reshape(-1, len(reps))
    phases = np.array(list(product(*[(0, 2) if a == g.inv[a] else range(4)
                                     for a in reps])), dtype=np.int16)
    angles = (phases @ mat.T) % 4
    signatures = np.minimum(angles, (-angles) % 4).astype('int8')
    classes = defaultdict(list)
    for i, row in enumerate(signatures):
        classes[row.tobytes()].append(i)

    # S generates. A translation staying on this grid corresponds to a
    # character of order dividing four, acting freely. Reflection either
    # preserves this orbit or doubles its size. Remove actual orbits until
    # the fibre is empty, so a possible third orbit cannot be overlooked.
    chars = np.array(list(product(*[range(0, 4, 4 // gcd(4, d)) for d in g.ds])),
                     dtype=np.int16)
    coords = np.array(list(product(*(range(d) for d in g.ds))), dtype=np.int16)
    shifts = (chars @ coords[list(reps)].T) % 4
    factor = prod(gcd(4, d) for d in g.ds)
    require(len(shifts) == factor, g.ds)
    collisions = 0
    for group in classes.values():
        if len(group) == factor:
            continue
        if len(group) == 2 * factor and not doubled_phase_is_character(g, reps, phases[group[0]]):
            continue
        remaining = {phases[i].tobytes() for i in group}
        count = 0
        while remaining:
            z = np.frombuffer(next(iter(remaining)), dtype=np.int16)
            orbit = {row.tobytes() for sign in (-1, 1) for row in ((shifts + sign * z) % 4)}
            require(orbit <= remaining, g.ds, reps, k)
            remaining -= orbit
            count += 1
        require(count == 1 or (count == 2 and special), g.ds, pos, k, count)
        collisions += int(count == 2)
    return len(phases), collisions


def check_low():
    out = Counter()
    for n in range(4, 17):
        for ds in factors(n):
            g = Group(ds)
            for k in (4, 5, 6):
                if (3 * n) % k:
                    continue
                for s in g.supports(3 * n // k):
                    if g.last_ball(s) is None:
                        continue
                    special = g.triple_cosets(s, k, True)
                    if max(ds) == 2:
                        number, collisions = binary(g, s, k)
                    else:
                        number, collisions = fourth_roots(g, s, k, special)
                    out['supports'] += 1
                    out['assignments'] += number
                    out['special'] += int(special)
                    out['two_orbit_fibres'] += collisions
    require(out == Counter(supports=8672, assignments=4131868,
                           special=25, two_orbit_fibres=36), out)
    print("Low orders", dict(out))


if __name__ == "__main__":
    check_low()
