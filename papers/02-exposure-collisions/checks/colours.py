"""Exact finite checks for the terminal colour arguments in paper 02."""
from itertools import combinations, permutations, product
from collections import Counter, defaultdict


def parity(p):
    return sum(a > b for a,b in combinations(p,2)) % 2


def partitions(n, t=(0,)):
    if len(t) == n:
        yield t
    else:
        for c in range(max(t)+2):
            yield from partitions(n, t+(c,))


def switch(n):
    # For distinct colours all inserted edges are nonmonochromatic.
    # For a repeated colour, choose an odd permutation fixing its assignment.
    count = 0
    for c in partitions(n):
        if len(set(c))<n:
            i,j = next((i,j) for i,j in combinations(range(n),2) if c[i]==c[j])
            p = list(range(n))
            p[i],p[j] = j,i
            assert parity(p) and tuple(c[j] for j in p)==c
        else:
            assert all(c[i]!=c[j] for i,j in combinations(range(n),2))
        count += 1
    print(n,"terminals,",count,"equality patterns")


def incidence():
    # The only remaining case has distinct colours 0,...,4 on T.
    # Colour 5 is the possible new colour of the fixed sixth vertex.
    # Unused colours of Y have identical incidence effects. Give them
    # a single symbol -1, and sum grouped by the colour multiset on Y.
    # Expanding unused colours with prescribed multiplicities gives a
    # common factor independent of the terminal permutation.
    edges = list(combinations(range(4),2))
    placements = [(p+(5,),1-2*parity(p)) for p in permutations(range(5))]
    groups = defaultdict(Counter)
    total = 0
    for star in range(6):
        colours = tuple(range(5))+(star,)
        for y in product(range(-1, max(colours)+1), repeat=4):
            # No exponent can exceed 12. Each nibble records the number
            # of monochromatic edges of one specified colour.
            cost = [[((y[i]==c)+(y[j]==c)) << (4*c) for i,j in edges]
                    for c in colours]
            row = groups[star,tuple(sorted(y))]
            for p,sign in placements:
                key = sum(cost[i][p[i]] for i in range(6))
                row[key] += sign
                total += 1
    assert all(all(x==0 for x in row.values()) for row in groups.values())
    print(len(groups),"colour groups,",total,"incidence assignments, all parity differences zero")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    switch(4)
    switch(5)
    incidence()
