"""Independent cut, cyclic shift, and finite transversal checks."""
from math import ceil
from itertools import combinations, product
from collections import Counter
from observations import failure, from_masks


def require(ok,info):
    if not ok:
        raise AssertionError(info)


def interval_design(n,r,h):
    if h==1:
        return [1+sum(1<<j for j in range(i,min(n,i+r-1)))
                for i in range(1,n,r-1)]
    if r==2:
        rows = [(1<<i) + (1<<((i+1)%n)) for i in range(n)]*(h//2)
        if h%2:
            k = n//2
            rows.extend((1<<i)+(1<<(i+k)) for i in range(n-k))
        return rows
    m = (n*h+r-1)//r
    return [sum(1<<((i+j)%n) for j in range(r)) for i in range(n)
            for _ in range((i+1)*m//n-i*m//n)]


def check_intervals():
    count = cuts = 0
    for n in range(2,13):
        for r in range(2,n+1):
            for h in range(1,10):
                rows = interval_design(n,r,h)
                target = ceil((n-1)/(r-1)) if h==1 else ceil(n*h/r)
                require(len(rows)==target,(n,r,h))
                require(max(v.bit_count() for v in rows)<=r,(n,r,h))
                for bitset in range(1,1<<(n-1)):
                    crossing = sum(0<(row&bitset)<row for row in rows)
                    require(crossing>=h,(n,r,h,bitset))
                    cuts += 1
                count += 1
    print('Generic interval/cycle designs:',count,'complementary cut pairs:',cuts)


def check_shifts():
    total = 0
    for q in range(3,9):
        full = (1<<q)-1
        for U in range(1<<q):
            for V in range(1<<q):
                if U==V and U in (0,full):
                    continue
                cut = 0
                for j in range(q-1):
                    shifted = ((U<<j) | (U>>(q-j))) & full
                    cut += (shifted ^ V).bit_count()
                    if j>=1:
                        require(cut>=j+1,(q,U,V,j))
                        total += 1
    print('Nontrivial cuts in consecutive cyclic matchings:',total)


def check_transversal():
    total = 0
    for r,q in [(3,3),(3,5),(4,7),(4,13),(5,25),(6,121)]:
        pairs = Counter()
        for u,v in product(range(q),repeat=2):
            row = tuple(i*q+(u+i*v)%q for i in range(r))
            pairs.update(combinations(row,2))
            total += 1
        require(len(pairs)==r*(r-1)*q*q//2 and set(pairs.values())=={1},(r,q))
    print('Transversal layers: 6, lines:',total,'all cross pairs covered once')


def check_triples():
    # For all 1,024 simple lists of pairs/triples on four coordinates,
    # compare the cut count on 5 vertices with the full integer search.
    n = 4
    candidates = [v for v in range(1<<n) if v.bit_count() in (2,3)]
    partitions = [(A,B) for A in range(1,1<<n) for B in range(1,A)
                  if A&B==0]
    require(len(partitions)==25,'partitions')
    hist = Counter()
    for s in range(1<<len(candidates)):
        masks = [v for j,v in enumerate(candidates) if s>>j&1]
        h = min(sum((A&v).bit_count()==(B&v).bit_count()==1
                    for v in masks) for A,B in partitions)
        hist[h] += 1
        M = from_masks(n,masks)
        if h:
            require(failure(M,n,h) is None,(h,masks))
        require(failure(M,n,h+1) is not None,(h+1,masks))
    print('All pair/triple lists on four positions by distance:',dict(sorted(hist.items())))
    for n in range(2,7):
        for h in range(1,4):
            M = from_masks(n,[v for v in range(1<<n) if v.bit_count()==2]*h)
            require(failure(M,n,h) is None,(n,h))
            require(failure(M,n,h+1) is not None,(n,h))
    print('Pair multiplicities: all 15 cases at their exact distance')


def main():
    check_intervals()
    check_shifts()
    check_transversal()
    check_triples()


if __name__ == '__main__':
    main()
