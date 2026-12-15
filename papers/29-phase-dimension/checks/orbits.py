"""Independently compare all correlation coefficients for the example in the guide.

Each argument is a residue modulo 108, in units of pi/54. Equality of
cosines is equality up to sign. No floating point operations are needed.
"""
from itertools import combinations_with_replacement, product


def dot(u, v):
    return sum(a*b for a,b in zip(u,v))


def examples(h):
    # Frequencies in C27 x Ch, with h either 1 or 3.
    order = 108
    axes = (1,4,10)
    U = ((1,-2,-2),(1,-1,3),(2,2,-1))
    inv27 = ((5,6,8),(-7,-3,5),(-4,6,-1))
    angles = [tuple(dot(row,signs) for row in inv27)
              for signs in product((1,-1),repeat=3)]
    systems = []
    for theta in angles:
        if any(abs(dot(row,theta)) != 27 for row in U):
            raise AssertionError(('basis phases',theta))
        phases = {(0,y):(0,9,-9)[y] for y in range(h)}
        for (i,x),y,s in product(enumerate(axes),range(h),(1,-1)):
            phases[(x*s % 27,y)] = theta[i]*s
        systems.append(phases)
    S = sorted(systems[0])

    # Translation characters have exponents 4*j*x + (108/h)*k*y.
    orbits = set()
    for phases in systems:
        key = min(tuple((sg*phases[(x,y)]+4*j*x+(108//h)*k*y)%order
                        for x,y in S)
                  for sg,j,k in product((1,-1),range(27),range(h)))
        orbits.add(key)
    results = []
    reflected = [[] for _ in angles]
    oriented = [[] for _ in angles]
    for length in range(1,7):
        zero = 0
        for word in combinations_with_replacement(S,length):
            if sum(x for x,y in word)%27 or sum(y for x,y in word)%h:
                continue
            zero += 1
            for i,phases in enumerate(systems):
                arg = sum(phases[e] for e in word)%order
                reflected[i].append(min(arg,(-arg)%order))
                oriented[i].append(arg)
        results.append((length, zero,
                        len({tuple(v) for v in reflected}),
                        len({tuple(v) for v in oriented})))
    count = 4 if h == 1 else 8
    if (len(orbits) != count or [v[2] for v in results] != [1,1,1,1,1,count]
            or [v[3] for v in results] != [1,1,1,1,8,8]):
        raise AssertionError((h,len(orbits),results))
    print('C27 x C%d. Distinct translation/inversion orbits: %d' % (h,len(orbits)))
    print('order, zero-sum multisets, cumulative reflected and oriented classes')
    for row in results:
        print(*row)


def main():
    examples(1)
    examples(3)


if __name__ == '__main__':
    main()
