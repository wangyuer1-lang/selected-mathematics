"""A direct exact audit of exceptional slopes in the squarefree algebra.
Requires sites.py from this collection. No floating-point eigenvalues are used.
"""
from itertools import combinations,combinations_with_replacement as lists
from fractions import Fraction as Q
from functools import lru_cache
from math import prod,comb,gcd
from pathlib import Path
from collections import Counter
import json,sys
from sites import matching_rows,pair_rank,delta

def cat(s):return comb(2*s,s)//(s+1)
def nd(s,x):
    return (sum((s+1-i)*x**i for i in range(s+1)),
            sum((i+1)*x**i for i in range(s+1)))
def rate(s,p,q):
    a,b=nd(s,Q(q,p))
    return p*a/b
def spectrum(p,a,q,b):
    assert p!=q and (a+b)%2
    ans=Counter()
    for s in range(min(a,b)+1):
        x,r,y,t=(p,a,q,b) if (a-s)%2 else (q,b,p,a)
        mult=delta(r,(r-s-1)//2)*delta(t,(t-s)//2)
        assert mult>0
        ans[rate(s,x,y)]+=mult
    assert sum(ans.values())==cat((a+b+1)//2)
    if min(p,q)>0:assert len(ans)==min(a,b)+1
    return ans

@lru_cache(None)
def rows(n):
    T=matching_rows(n+1)
    return [[(I,x)for I,x in R.items()if I<1<<n]for R in T]
@lru_cache(512)
def grams(z):
    n=len(z)
    assert n%2
    R=rows(n)
    S=[dict(r)for r in R]
    allmask=(1<<n)-1
    d={I:prod(w for i,w in enumerate(z)if I>>i&1)for I in range(1<<n)}
    def mat(h):
        return tuple(tuple(sum(d[I^h]*a*T.get(I,0)for I,a in r)for T in S)for r in R)
    return mat(0),mat(allmask)
def pencil(z,u):
    A,B=grams(z)
    p,q=Q(u).as_integer_ratio()
    return [[q*a-p*b for a,b in zip(x,y)]for x,y in zip(A,B)]
def inertia(A):
    """Integer congruences. Return counts of negative, zero and positive entries."""
    a=[list(r) for r in A]
    p=n=0
    while a:
        h=len(a)
        i=next((i for i in range(h)if a[i][i]),None)
        if i is None:
            ij=next(((i,j)for i in range(h)for j in range(i+1,h)if a[i][j]),None)
            if ij is None:return n,h,p
            i,j=ij
            a[i]=[x+y for x,y in zip(a[i],a[j])]
            for t in range(h):a[t][i]+=a[t][j]
        a[0],a[i]=a[i],a[0]
        for r in a:r[0],r[i]=r[i],r[0]
        d=a[0][0]
        n+=int(d<0);p+=int(d>0)
        sign=1 if d>0 else -1
        b=[[abs(d)*r[j]-sign*r[0]*a[0][j]for j in range(1,h)]for r in a[1:]]
        g=gcd(*(x for r in b for x in r))
        a=[[t//g for t in r]for r in b]if g>1 else b
    return n,0,p
@lru_cache(16000)
def counts(z,t):return inertia(pencil(z,t))

def verify_direct():
    trials=[];ranks=0
    for k in range(1,5):
        n=2*k+1
        for i in range(n+1):
            z=tuple([1]*i+[2]*(n-i))
            ans=spectrum(1,i,2,n-i)
            for t,num in ans.items():
                aug=[x*t.denominator for x in z]+[-t.numerator]
                assert comb(n+1,k)-pair_rank(aug)==num
                assert counts(z,t)[1]==num
                ranks+=1
            trials.append(dict(k=k,ones=i,twos=n-i,spectrum={str(t):c for t,c in sorted(ans.items())}))
    return trials,ranks
def max_nullity():
    checks=0
    for m in range(1,5):
        for z in lists((-2,-1,1,2),2*m):
            p=Counter(z)
            bad=len(p)==2 and z[0]==-z[-1] and p[z[0]]%2==1
            R=pencil(z[:-1],-z[-1])
            assert (not any(x for r in R for x in r))==bad
            checks+=1
    A,B=grams((1,-1,-1))
    assert A==B and inertia(B)==(1,0,1)
    return checks

def audit_bounds():
    lists_checked=0
    comparisons=0
    for k in range(1,4):
        n=2*k+1
        for z in lists((1,2,3,4),n):
            lo=z[0];hi=z[-1]
            A,B=grams(z)
            h=cat(k+1);d=cat(k)
            assert inertia(B)==inertia(A)==(0,0,h)
            R,S=grams(tuple(Q(1,x)for x in z))
            for D,E in ((A,S),(B,R)):
                assert all(x==prod(z)*y for r,t in zip(D,E)for x,y in zip(r,t))
            if lo<hi:
                for t in set(z):
                    i,e,j=counts(z,t)
                    assert i+e>=d and j+e>=d and e<=h-d
                    if lo<t<hi:assert e<=h-2*d
                i,e,j=counts(z,lo)
                assert (i==0)==(len(set(z[1:]))==1)
                i,e,j=counts(z,hi)
                assert (j==0)==(len(set(z[:-1]))==1)
                i,e,j=counts(z,rate(k,lo,hi))
                assert i==0 and e==int(z.count(lo)==k+1 and z.count(hi)==k)
                i,e,j=counts(z,rate(k,hi,lo))
                assert j==0 and e==int(z.count(hi)==k+1 and z.count(lo)==k)
            lists_checked+=1
            # For a restriction, its repeated negative and positive counts
            # cannot exceed those of the full matrix at any test threshold.
            for r in range(1,k+1):
                for v in set(combinations(z,2*r-1)):
                    for t in (Q(1,2),1,Q(3,2),2,3,4,6):
                        i,e,j=counts(z,t);b,f,c=counts(v,t)
                        assert i>=b*cat(k+1-r) and j>=c*cat(k+1-r)
                        comparisons+=1
    return lists_checked,comparisons
def algebra():
    rows=0
    for s in range(51):
        # coefficient-by-coefficient signs in the monotonicity identity
        a=[0]*(2*s+2)
        for i in range(s+2):
            for j in range(s+1):
                a[i+j]+=(i+1)*(s+1-j)-(j+1)*(s+2-i)
        assert a==[-comb(j+2,2)for j in range(s+1)]+[comb(j+2,2)for j in reversed(range(s+1))]
        rows+=len(a)
    return rows
def main():
    if not __debug__:raise RuntimeError('enable assertions')
    tests,n=verify_direct()
    q=max_nullity()
    m,l=audit_bounds()
    a=algebra()
    v=dict(twoValues=tests,directRanks=n,extremalPatterns=q,
           positiveLists=m,interlacingTests=l,monotonicityCoefficients=a)
    f=Path(__file__).resolve().parent/'expected'/'gram.json'
    s=json.dumps(v,sort_keys=True,indent=2)+'\n'
    assert f.read_text(encoding='utf-8')==s
    print('PASS',n,'original ranks,',q,'complex-bound cases,',m,'positive lists,',
            l,'interlacing tests,',a,'monotonicity coefficients')
if __name__=='__main__':main()
