"""Independent finite check for distance one, with no lattice library.

Enumerate normalized vectors using only the elementary determinant bound.
For each active pattern, test the other side by gcd of square minors.
The enumeration is exhaustive for the supplied subset and signed matrices.
"""
from itertools import combinations, product
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path
import json


def decode(item):
    n = item['n']
    if 'signs' in item:
        return [[{'-':-1, '+':1, '.':0}[x] for x in v] for v in item['signs']]
    return [[int(bool(mask & (1 << j))) for j in range(n)] for mask in item['masks']]


@lru_cache(maxsize=100000)
def det(matrix):
    # Laplace expansion down the first column.
    if not matrix:
        return 1
    return sum((-1)**i*r[0]*det(tuple(v[1:] for j,v in enumerate(matrix) if i!=j))
               for i,r in enumerate(matrix) if r[0])


def primitive(rows,d):
    g = 0
    for minor in combinations(rows,d):
        g = gcd(g,det(minor))
        if g == 1:
            return True
    return False


def relevant_primes(d,signed):
    # Hadamard on the matrix, or on a bordered sign matrix.
    bound = isqrt(d**d) if signed else isqrt((d+1)**(d+1))//(1<<d)
    for p in range(2,max(2,bound)+1):
        if all(p%i for i in range(2,isqrt(p)+1)):
            yield p


def check(M):
    n = len(M[0])
    signed = any(x<0 for row in M for x in row)
    vectors = patterns = 0
    for d in range(1,n//2+1):
        for A in combinations(range(n),d):
            B = tuple(j for j in range(n) if j not in A)
            V = [tuple(r[j] for j in B) for r in M]
            # The integer mask of active rows can be tabulated by
            # oriented nonzero row restriction, ignoring zero projections.
            groups = {}
            for i,r in enumerate(M):
                u = tuple(r[j] for j in A)
                if any(u) and any(V[i]):
                    groups[u] = groups.get(u,0) | (1<<i)
            patterns_here = set()
            for p in relevant_primes(d,signed):
                for rest in product(range(1,p),repeat=d-1):
                    x = (1,)+rest
                    vectors += 1
                    mask = 0
                    for u,bits in groups.items():
                        if sum(a*b for a,b in zip(x,u)) % p:
                            mask |= bits
                    patterns_here.add(mask)
            # If a smaller active set generates, every superset does.
            minimal = []
            for mask in sorted(patterns_here,key=lambda z:(z.bit_count(),z)):
                if any(b & mask == b for b in minimal):
                    continue
                patterns += 1
                projected = tuple(v for j,v in enumerate(V) if (mask>>j)&1)
                if not primitive(projected,n-d):
                    return False,vectors,patterns
                minimal.append(mask)
    return True,vectors,patterns


def main():
    for fn,target in [('designs.json',True),('obstructions.json',False)]:
        cases = json.loads(Path(__file__).with_name(fn).read_text('utf-8'))
        for item in cases:
            result,vectors,patterns = check(decode(item))
            if result != target:
                raise AssertionError(item['name'])
            print(item['name'], 'valid' if result else 'ambiguous',
                  'normalized vectors', vectors, 'minor-gcd tests',patterns)


if __name__ == '__main__':
    main()
