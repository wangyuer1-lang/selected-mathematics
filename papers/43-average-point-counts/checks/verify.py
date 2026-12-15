"""Verify the integer certificates in bounds.csv and minors.csv. Python 3.10+.
This checker does not import or run the certificate search.
"""
from collections import Counter,defaultdict
import csv
from functools import lru_cache
from itertools import permutations
from math import gcd,prod
from pathlib import Path
B=Path(__file__).resolve().parent

def numbers(s):return tuple(map(int,s.split()))
def rows(file):
    with (B/file).open(encoding="ascii",newline="") as fp:
        yield from csv.reader(fp)
@lru_cache(None)
def divisors(n):return [k for k in range(1,n+1) if n%k==0]
@lru_cache(None)
def mu(n):
    if n==1:return 1
    return -sum(mu(d) for d in divisors(n) if d<n)
@lru_cache(None)
def ram(r,k):
    return sum(d*mu(r//d) for d in divisors(gcd(r,k)))
def phi(n):return ram(n,0)
def weight(D):return sum(map(phi,D))
def prefix(m):return weight(range(1,m+1))
def det(a):
    n=len(a)
    return sum((-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:])*
               prod(a[j][p[j]] for j in range(n))
               for p in permutations(range(n)))

@lru_cache(1500)
def poly(D):
    # Use the formal Euler product rather than dividing out cyclotomic
    # polynomials one by one. Keep the sign at degree zero.
    L=weight(D)
    powers=Counter()
    for d in D:
        for e in divisors(d):
            powers[e]+=mu(d//e)
    p=[-1 if 1 in D else 1]+[0]*L
    for k,i in powers.items():
        for _ in range(max(i,0)):
            for j in range(L,k-1,-1):p[j]-=p[j-k]
        for _ in range(max(-i,0)):
            for j in range(k,L+1):p[j]+=p[j-k]
    assert p[L]==1
    return tuple(p)

def fold(g,D,r):
    L=weight(D)
    c=[0]*r
    for j,t in enumerate(poly(D)):c[(g-L+j)%r]+=t
    return c
def row(g,D,r,h):
    c=fold(g,D,r)
    return [sum(t*ram(r,(j-k)%r) for j,t in enumerate(c)) for k in range(h)]
def distinct(g,D,r):
    # Tr(|u-sigma_a(u)|^2)>0 verifies u != sigma_a(u). Conjugating
    # proves distinctness between any two values in the orbit.
    c=fold(g,D,r)
    for a in range(2,r):
        if gcd(a,r)>1:continue
        v=c[:]
        for j,t in enumerate(c):v[a*j%r]-=t
        sq=sum(x*y*ram(r,(j-k)%r) for j,x in enumerate(v) for k,y in enumerate(v))
        if sq<=0:return False
    return True

def closing(g,m,R,rule):
    assert all(1<=r<=m for r in R)
    h=g-2*weight(R)
    if rule=="pointwise":
        assert h<0
    elif rule=="one equation":
        assert h>=0 and h*(h+1)<2*(g-1)
    elif rule=="quadratic tie":
        assert (g,m,R)==(7,3,{1,2})
    elif rule=="several equations":
        orders=sorted(set(range(1,m+1))-R,key=lambda r:-phi(r))
        assert 0<weight(orders)<=g
        assert h>=0
        for b in range(1,len(orders)+1):
            w=weight(orders[:b])
            hh=g-2*(prefix(m)-w)
            assert hh<0 or hh*(hh+1)<b*(2*(g-w)+b+1),(g,m,b,w,hh)
    else:raise ValueError(rule)

def main():
    # Cross-check the arithmetic utilities against direct counts.
    for n in range(1,61):
        assert phi(n)==sum(gcd(n,j)==1 for j in range(1,n+1))
        assert poly(tuple(divisors(n)))==(-1,)+(0,)*(n-1)+(1,)
    minors=defaultdict(list)
    source=rows("minors.csv")
    assert next(source)==['g','m','D','h','rows','det','orders_obtained']
    minor_count=one_d=0
    for g,m,D,h,I,v,U in source:
        g,m,D,h,I,v,U=int(g),int(m),numbers(D),int(h),numbers(I),int(v),numbers(U)
        S=set(range(1,m+1))
        assert 4<=g<=1024 and m>=4 and h==g-2*weight(D)>0
        assert tuple(sorted(set(D)))==D and set(D)<=S
        assert len(set(I))==len(I)==h and set(I)<=S-set(D)
        assert set(U)<=S-set(D)
        assert det([row(g,D,r,h) for r in I])==v!=0
        if h==1:
            one_d+=1
            assert all(distinct(g,D,r) for r in U)
        else:
            # theta=1/4 is strictly admissible at every m>=4.
            assert h>=2 and 5<2*(m//2+1)
        minors[g,m].append(U)
        minor_count+=1
    print("Signed nonzero determinants checked:",minor_count)
    print("One-direction certificates checked by cyclotomic traces:",one_d)
    counts=Counter()
    rules=Counter()
    exact=[]
    source=rows("bounds.csv")
    assert next(source)==["g","m0","upper","closing_rule","covered_orders","number_of_minors"]
    for index,(g,lo,m,rule,R,number) in enumerate(source,4):
        g,lo,m,number=int(g),int(lo),int(m),int(number)
        assert g==index and 2*prefix(lo-1)<=g<2*prefix(lo)
        assert lo<=m<=lo+2 and m>=3
        certs=minors.pop((g,m),[])
        assert number==len(certs)
        obtained={1,2}
        for w in certs:obtained.update(w)
        assert tuple(sorted(obtained))==numbers(R)
        closing(g,m,obtained,rule)
        rules[rule]+=1
        counts[m-lo]+=1
        if m==lo:exact.append(g)
    assert index==1024 and not minors
    print("Certified dimensions 4..1024:",sum(counts.values()))
    print("Upper order minus pointwise threshold:",dict(sorted(counts.items())))
    print("Closing arguments:",dict(sorted(rules.items())))
    print("Certified equality at the pointwise threshold:",*exact)
    print("PASS. Generic recovery only. Search failures have no lower-bound meaning.")
if __name__=="__main__":
    if not __debug__:raise RuntimeError("requires assertions")
    main()
