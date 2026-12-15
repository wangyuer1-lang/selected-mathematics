"""Recheck all measurement lists, including actual ambiguity examples."""
from itertools import combinations, product
from collections import Counter
from pathlib import Path
import json
from observations import failure, difference, read_rows, weight, dot, from_masks

ROOT = Path(__file__).resolve().parent


def require(value, info):
    if not value:
        raise AssertionError(info)


def load(name):
    return json.loads((ROOT/name).read_text(encoding='utf-8'))


def binary_minimum(rows,n):
    # Enumerate disjoint binary supports and count common hits by bitsets.
    hits = [sum(1<<j for j,r in enumerate(rows)
                if sum(c for i,c in enumerate(r) if x>>i&1)%2)
            for x in range(1<<n)]
    return min((hits[x] & hits[y]).bit_count()
               for x in range(1,1<<n) for y in range(1,x) if not (x&y))


def nonzero_vectors(n,p):
    for v in product(range(p),repeat=n):
        if any(v):
            yield v


def same_prime_fails(M,n,p):
    # For each disjoint support pair enumerate vectors of full support.
    # The first active coefficient may be fixed at one on either side.
    masks = {}
    for v in nonzero_vectors(n,p):
        if next(x for x in v if x)!=1:
            continue
        S = sum(1<<i for i,x in enumerate(v) if x)
        active = sum(1<<j for j,r in enumerate(M) if dot(v,r)%p)
        masks.setdefault(S,set()).add(active)
    for S,T in combinations(masks,2):
        if S&T:
            continue
        if any(a&b==0 for a in masks[S] for b in masks[T]):
            return True
    return False


def angle_value(row,angles):
    # Integer code for cos(k pi / 6). Values with equal cosine have the same code.
    t = dot(row,angles)%12
    return min(t,12-t)


def angular_check(M,n,s):
    theta = (3,)*s+(2,)*(n-s)
    phi = (-3,)*s+(2,)*(n-s)
    cross = tuple(int(j in (0,s)) for j in range(n))
    require(all(angle_value(r,theta)==angle_value(r,phi) for r in M),n)
    require((angle_value(cross,theta),angle_value(cross,phi))==(5,1),n)
    require(failure(M+[cross],n) is None,'cross pair')
    # Enumerate signs, fixing the last sign to remove simultaneous reversal.
    seen = {}
    repaired = set()
    for signs in product((1,-1),repeat=n-1):
        vec = tuple(x*y for x,y in zip(theta,signs+(1,)))
        data = tuple(angle_value(r,vec) for r in M)
        seen[data] = seen.get(data,0)+1
        repaired.add(data+(angle_value(cross,vec),))
    require(len(repaired)==2**(n-1),n)
    require(Counter(seen.values())=={5:{1:14,2:1},7:{1:56,2:4}}[n],n)
    return len(seen),len(repaired)


def main():
    cases = load('designs.json')
    table = [(2,1,2,2),(3,3,2,3),(4,5,3,10),(5,8,3,15),(6,9,4,41),
             (7,13,4,63),(8,16,5,225),(8,16,4,339),(8,17,4,270)]
    require(len(cases)==len(table),'missing input')
    deletions = 0
    for d,expected in zip(cases,table):
        n = d['n']
        M = read_rows(n,d)
        stats = {}
        require(failure(M,n,1,stats) is None,d['name'])
        measured = (n,len(M),max(map(weight,M)),stats['integer_span_tests'])
        require(measured==expected,measured)
        require(binary_minimum(M,n)==1,d['name'])
        for i in range(len(M)):
            smaller = M[:i]+M[i+1:]
            w = failure(smaller,n)
            require(w is not None and not difference(smaller,w),(d['name'],i))
            deletions += 1
        print(d['name'],'n, m, width, span tests',measured)
    sign_rows = read_rows(8,cases[-2])
    abs_rows = [tuple(abs(x) for x in r) for r in sign_rows]
    x,y = (0,0,0,0,0,0,1,0),(0,2,1,0,2,2,0,1)
    require(not difference(abs_rows,dict(p=2,q=3,x=x,y=y)), 'changing signs')
    replaced = set(abs_rows)-set(from_masks(8,[44]))
    replaced.update(from_masks(8,[88,228]))
    require(replaced==set(read_rows(8,cases[-1])), '17 rows')
    print('Rows individually essential in these lists:',deletions)
    print('Unsigned version of signed-8 fails. Replacing 44 with 88,228 passes.')
    for d in load('obstructions.json'):
        n = d['n']
        M = read_rows(n,d)
        s = {5:1,7:3}[n]
        w = failure(M,n)
        require(w and (w['p'],w['q'])==(2,3) and not difference(M,w), w)
        require(not same_prime_fails(M,n,2),n)
        require(same_prime_fails(M,n,3)==(n==5),n)
        counts = angular_check(M,n,s)
        print(d['name'],'extra rows',len(M),'witness',w)
        print('  Sign classes seen before and after one cross pair',counts)


if __name__ == '__main__':
    main()
