"""Exact verification of fixed cosine observations on a torus.

Coordinates of the input arrays are ordinary integer coefficients.
The individual cosines are understood to be known, with no errors.
No numerical values of angles or cosines are needed.

The search uses disjoint supports, modular normal vectors and integer
row reduction. It is intended for small dimensions. Large coefficients,
widths or requested distances can make the enumeration expensive.
"""
from itertools import combinations
from functools import lru_cache
from math import prod
import argparse
import json


def dot(v,w):
    return sum(x*y for x,y in zip(v,w))


def unit(n,j):
    return tuple(int(i==j) for i in range(n))


def project(v,group):
    return tuple(v[j] for j in group)


def weight(row):
    return sum(x!=0 for x in row)


def from_masks(n,masks):
    if any(type(s) is not int or s<=0 or s>=1<<n for s in masks):
        raise ValueError('invalid positive mask')
    return [tuple((s>>i)&1 for i in range(n)) for s in masks]


def row_text(r):
    return ''.join('+' if x==1 else '-' if x==-1 else '.' for x in r)


def read_rows(n,data):
    if 'masks' in data:
        M = from_masks(n,data['masks'])
    elif 'signs' in data:
        M = [tuple({'+':1,'-':-1,'.':0}[c] for c in r) for r in data['signs']]
    else:
        M = [tuple(r) for r in data['rows']]
    if any(len(r)!=n or any(type(x) is not int for x in r) for r in M):
        raise ValueError('invalid dimensions or non-integer coefficients')
    return M


def row_basis(rows):
    # Integer Euclidean elimination preserves the row lattice. Only
    # triangular form and its diagonal are needed for membership in Z^d.
    out = [list(r) for r in rows if any(r)]
    d = len(out[0]) if out else 0
    k = 0
    for j in range(d):
        i = next((i for i in range(k,len(out)) if out[i][j]),None)
        if i is None:
            continue
        out[i],out[k] = out[k],out[i]
        for i in range(k+1,len(out)):
            while out[i][j]:
                q = out[k][j]//out[i][j]
                out[k] = [x-q*y for x,y in zip(out[k],out[i])]
                out[k],out[i] = out[i],out[k]
        k += 1
    return out[:k]


def prime_divisor(n):
    if n%2==0:
        return 2
    d = 3
    while d*d<=n:
        if n%d==0:
            return d
        d += 2
    return n


def modular_kernel(rows,d,p):
    # A single nonzero vector of the right kernel over F_p, or None.
    basis = {}
    for r in rows:
        v = [x%p for x in r]
        for j in range(d):
            if not v[j]:
                continue
            if j in basis:
                v = [(x-v[j]*y)%p for x,y in zip(v,basis[j])]
            else:
                a = pow(v[j],-1,p)
                basis[j] = [x*a%p for x in v]
                break
    if len(basis)==d:
        return None
    z = [0]*d
    z[next(j for j in range(d) if j not in basis)] = 1
    for j in sorted(basis,reverse=True):
        z[j] = -dot(basis[j],z)%p
    return tuple(z)


def obstruction(rows,d):
    R = row_basis(rows)
    index = abs(prod(r[i] for i,r in enumerate(R))) if len(R)==d else 0
    if index==1:
        return None
    p = prime_divisor(index)
    z = modular_kernel(rows,d,p)
    if not z or any(dot(z,r)%p for r in rows):
        raise AssertionError('invalid modular obstruction')
    return p,z


@lru_cache(None)
def determinant(A):
    if not A:
        return 1
    return sum((-1)**i*x*determinant(tuple(row[:i]+row[i+1:] for row in A[1:]))
               for i,x in enumerate(A[0]) if x)


@lru_cache(None)
def cofactors(rows,d):
    return tuple((-1)**j*determinant(tuple(r[:j]+r[j+1:] for r in rows))
                 for j in range(d))


def prime_factors(x):
    x = abs(x)
    while x>1:
        p = prime_divisor(x)
        yield p
        while x%p==0:
            x //= p


def normals(rows,d):
    """Candidate first-side vectors in a minimal-support obstruction.

    The binary full-support vector is always tried. A nonbinary vector
    is needed only if its zero rows span Q^d, but have modular rank
    exactly d-1. Take cofactors of d-1 independent rows. Each possible
    prime divides some nonzero determinant obtained by adding a row.
    """
    yield 2,(1,)*d
    rays = set()
    for r in rows:
        if any(r):
            rays.add(max(r,tuple(-x for x in r)))
    if len(rays)<d:
        return
    seen = set()
    for sub in combinations(sorted(rays),d-1):
        z = cofactors(sub,d)
        if not all(z):
            continue
        primes = set()
        for r in rays:
            primes.update(prime_factors(dot(r,z)))
        for p in sorted(primes-{2}):
            if not all(x%p for x in z):
                continue
            a = pow(z[0],-1,p)
            rep = p,tuple(x*a%p for x in z)
            if rep not in seen:
                yield rep
                seen.add(rep)


def lift(v,positions,n):
    z = [0]*n
    for t,x in zip(positions,v):
        z[t] = x
    return tuple(z)


def difference(rows,w):
    p,q = w['p'],w['q']
    x,y = w['x'],w['y']
    if not any(x) or not any(y) or any(a*b for a,b in zip(x,y)):
        raise AssertionError('disjoint nonzero vectors required')
    return [j for j,r in enumerate(rows) if dot(r,x)%p and dot(r,y)%q]


def failure(rows,n,h=1,statistics=None):
    """Return a witness of distance below h, or None if none exists."""
    if h<1 or n<2:
        raise ValueError('n >= 2 and h >= 1 required')
    stats = statistics if statistics is not None else {}
    stats.update(small_supports=0,candidates=0,integer_span_tests=0)
    for d in range(1,n//2+1):
        for A in combinations(range(n),d):
            stats['small_supports'] += 1
            B = [i for i in range(n) if i not in A]
            U = [project(r,A) for r in rows]
            V = [project(r,B) for r in rows]
            seen = set()
            for p,x in normals(U,d):
                active = tuple(i for i,r in enumerate(U) if dot(r,x)%p and any(V[i]))
                if active in seen:
                    continue
                seen.add(active)
                stats['candidates'] += 1
                keep = max(0,len(active)-h+1)
                for good in combinations(active,keep):
                    stats['integer_span_tests'] += 1
                    bad = obstruction([V[j] for j in good],n-d)
                    if bad:
                        q,y = bad
                        w = dict(p=p,x=lift(x,A,n),q=q,y=lift(y,B,n))
                        w['different_rows_zero_based'] = difference(rows,w)
                        if len(w['different_rows_zero_based'])>=h:
                            raise AssertionError('distance test failed')
                        return w
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('file',help='A JSON list of designs, or a single design')
    ap.add_argument('--distance',type=int,default=None)
    args = ap.parse_args()
    with open(args.file,encoding='utf-8-sig') as src:
        data = json.load(src)
    for desc in data if isinstance(data,list) else [data]:
        h = desc.get('h',1) if args.distance is None else args.distance
        n = desc['n']
        M = read_rows(n,desc)
        stats = {}
        w = failure(M,n,h,stats)
        print(json.dumps(dict(name=desc.get('name',''),n=n,m=len(M),
                  width=max(map(weight,M),default=0),distance_at_least=h,
                  passed=w is None,obstruction=w,checks=stats)))


if __name__=='__main__':
    main()
