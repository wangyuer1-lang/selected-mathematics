"""Finite checks for one-cut branch profiles. Uses only the standard library."""
from collections import Counter
from itertools import combinations_with_replacement, product
from functools import cache
from hashlib import sha256
from math import comb


@cache
def size(t):
    return 1+sum(map(size,t))


@cache
def forest(n, limit):
    if not n:
        return ((),)
    ans=[]
    for d in range(1,min(n,limit)+1):
        for x in tree(d):
            for y in forest(n-d,d):
                if y and size(y[0])==d and x>y[0]:
                    continue
                ans.append((x,)+y)
    return tuple(ans)


@cache
def tree(n):
    return forest(n-1,n-1)


def times(p,q,bound):
    out=Counter()
    for (w,m),x in p.items():
        for (r,l),y in q.items():
            if w+r<=bound:
                out[w+r,m+l]+=x*y
    return out


def var(j):
    # Six bits per exponent. All test forests have fewer than 64 sites.
    assert 0<j<64
    return 1<<(6*(j-1))


def prod(ts,bound):
    p=Counter({(0,0):1})
    for t in ts:
        p=times(p,branch(t),bound)
    return p


@cache
def branch(t):
    d=size(t)
    p=prod(t,d-1)
    q=p.copy()
    for (w,m),x in p.items():
        q[d,m+var(d-w)]+=x
    assert sum(q.values())==2**d
    return q


@cache
def profile(t):
    d=size(t)
    ctr=Counter()
    def visit(v):
        for u in v:
            ctr[size(u)]+=1
            visit(u)
    visit(t)
    row=tuple(ctr[j] for j in range(1,d))
    q=branch(t)
    assert row==tuple(q[j,var(j)] for j in range(1,d))
    for j in range(1,d):
        if 2*j!=d:
            assert q[d,var(j)+var(d-j)]==ctr[j]+ctr[d-j]
    return row


def verify(d,m,M):
    bound=(m-1)*d+M
    assert d*m+M<64
    candidates=0
    seen={}
    for small in forest(M,d-1):
        x=prod(small,M)
        for ts in combinations_with_replacement(tree(d),m):
            candidates+=1
            p=times(x,prod(ts,bound),bound)
            row=tuple(sorted(map(profile,ts)))
            # A collision of exact records always gives the same key.
            # A hash clash would only add an unnecessary comparison.
            key=sha256(repr(sorted(p.items())).encode()).digest()
            if key in seen:
                other,tree_list=seen[key]
                if row!=other:
                    assert prod(tree_list,bound)!=p
            else:
                seen[key]=row,small+ts
    assert candidates==len(forest(M,d-1))*comb(len(tree(d))+m-1,m)
    print(d,m,M,candidates,"families",len(seen),"keys",flush=True)
    return candidates


if __name__=="__main__":
    assert [len(tree(d)) for d in range(1,11)]==[1,1,2,4,9,20,48,115,286,719]
    for d in range(1,11):
        for t in tree(d):
            profile(t)
    e=(((),()),((),))
    f=((((),),),(),())
    assert profile(e)==profile(f)==(3,1,1,0,0)
    assert [branch(t)[4,var(1)+var(3)] for t in (e,f)]==[1,2]
    print("two six-vertex branches, common row and different quadratic coefficients")
    total=0
    for d in range(2,6):
        for m in (3,4):
            for M in range(4):
                total+=verify(d,m,M)
    for d,m,M in [(6,3,0),(6,3,1),(4,3,6),(4,4,6)]:
        total+=verify(d,m,M)
    print(total,"complete candidate families tested")
