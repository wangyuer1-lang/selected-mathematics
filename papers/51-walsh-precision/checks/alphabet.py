"""Exact checks for ACR-A06B. Requires Python 3.10+, standard library."""
from collections import Counter, defaultdict
from itertools import product
from math import comb, factorial
from random import Random

rng = Random(5062101)


def wal(a):
    a = list(a)
    i = 1
    while i < len(a):
        for j in range(len(a)):
            if not j & i:
                a[j],a[j+i] = a[j]+a[j+i],a[j]-a[j+i]
        i *= 2
    return a


def coeff(a):
    a = list(a)
    i = 1
    while i < len(a):
        for j in range(len(a)):
            if j & i:
                a[j] -= a[j^i]
        i *= 2
    return a


def orbits(A, d=3):
    M=1<<d
    seen=set()
    decks=defaultdict(list)
    matched = 0
    for x in product(A,repeat=M):
        if x in seen:
            continue
        orbit={tuple(x[i^j] for i in range(M)) for j in range(M)}
        seen.update(orbit)
        assert x == min(orbit)
        hist=tuple(sorted(x))
        pair=tuple(sum(x[i]*x[i^h] for i in range(M)) for h in range(M))
        assert list(pair)==[v//M for v in wal([u*u for u in wal(x)])]
        ref=tuple(A[0]+A[-1]-v for v in x)
        if sorted(ref)==list(hist):
            other=min(tuple(ref[i^h] for i in range(M)) for h in range(M))
            assert all(pair[h]==sum(ref[i]*ref[i^h] for i in range(M))
                       for h in range(M))
            matched+=len(orbit)
        else:
            other=None
        decks[hist,pair].append((x,other,len(orbit)))
    extra=bad=0
    for deck in decks.values():
        words={v[0] for v in deck}
        for w,other,cnt in deck:
            assert other is None or other in words
            extra+=cnt*bool(words-{w,other})
            bad+=cnt*(len(words)>1)
    assert len(seen)==len(A)**M
    if A==(-2,0,2):
        assert matched==sum(factorial(M)//(factorial(k)**2*factorial(M-2*k))
                            for k in range(M//2+1))
    if A==(0,1):
        assert matched==comb(M,M//2)
    print('A',A,'inputs',len(seen),'histogram symmetric',matched,
          'with rival',bad,'outside both orbits',extra)


def divided(Q,k):
    a=[{0}]+[set() for _ in range(k)]
    for q in Q:
        for i in range(k,0,-1):
            a[i]^={q|v for v in a[i-1] if not q&v}
    return a[k]


def digit_checks():
    checks=0
    for n in range(5,13):
        M=1<<n
        for _ in range(8):
            # A random small integer word, then adjust its constant and linear
            # group-ring coefficients until all Walsh values are multiples of 4.
            v=[rng.randrange(-4,5) for j in range(M)]
            for i in range(n):
                if sum(v[j] for j in range(M) if (j>>i)&1)%2:
                    v[1<<i]+=1
            v[0]-=sum(v)%4
            Z=wal(v)
            assert all(a%4==0 for a in Z)
            Q={s for s,c in enumerate(coeff([u//4 for u in Z]))
               if c%2 and s.bit_count()==2}
            for i in range(3):
                target=2<<i
                c=coeff([(u//4>>i)&1 for u in Z])
                A={s for s,t in enumerate(c) if t%2}
                assert all(s.bit_count()<=target for s in A)
                assert {s for s in A if s.bit_count()==target}==divided(Q,1<<i)
                checks+=1
    print('digit top-degree identities:',checks)


def rank(rows):
    piv={}
    for row in rows:
        while row:
            i=row.bit_length()
            if i not in piv:
                piv[i]=row
                break
            row^=piv[i]
    return len(piv)


def signs():
    total=0
    for n in range(8,11):
        M=1<<n
        cols=[j for j in range(M) if j.bit_count()<=3]
        for _ in range(7):
            mask=rng.randrange(M)
            c=rng.randrange(2)
            def q(v):
                return (sum(((v>>j)&3)==3 for j in range(0,n-1,2))
                        +(v&mask).bit_count()+c)&1
            restrictions=[sum(1<<k for k,j in enumerate(cols) if j&v==j)
                          for v in range(M) if q(v)==0]
            assert len(cols)-rank(restrictions)==n+1
            lin=[sum(q(v)*(1 if m==0 else bool(v&m))<<v for v in range(M))
                 for m in [0]+[1<<k for k in range(n)]]
            assert rank(lin)==n+1
            total+=1
    print('cubic spaces supported on a quadratic level:',total)


def anchors(A):
    D=max(A)
    cnt=0
    for B in [A,tuple(D-x for x in A)]:
        for row in (list(product(A,B)),):
            eligible={p:range(max(p)-D,min(p)+1) for p in row}
            # The extreme marks determine every other mark under the test equations.
            possibilities=[]
            for l in range(D+1):
                if all((l*(a+b-D))%D==0 and l*(a+b-D)//D in eligible[a,b]
                       for a,b in row):
                    possibilities.append(l)
                cnt+=len(row)
            assert possibilities==[0,D]
    print('extreme-pattern tests',A,cnt)


if __name__=='__main__':
    for A in [(0,1),(-2,0,2),(0,1,3),(0,1,2,3)]:
        orbits(A)
    digit_checks()
    signs()
    for A in [(0,1,2),(0,1,3),(0,2,5),(0,4,6,9)]:
        anchors(A)
    print('All finite checks passed.')
