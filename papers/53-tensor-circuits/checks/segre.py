"""Finite checks of shortest circuits, tree recovery and squarefree moments.
Python >=3.10. All field operations below are over specified prime fields.
"""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,product,permutations
from math import factorial as fac,comb,prod
from pathlib import Path
import json,sys

def base(A,p):
    B={}
    for r in A:
        v=list(r)
        for h in range(len(v)):
            x=v[h]
            if x:
                if h in B:
                    v=[(a-x*b)%p for a,b in zip(v,B[h])]
                else:
                    B[h]=[a*pow(x,-1,p)%p for a in v]
                    break
    return list(B.values())
def rank(A,p):return len(base(A,p))
def binary(A):
    B={}
    for r in A:
        while r:
            h=r.bit_length()
            if h in B:r^=B[h]
            else:B[h]=r;break
    return len(B)
def formula(m,q):
    def rec(i,n):
        if i==0:return F(n==0)
        return sum((F(prod(range(q-e,q-1)),fac(e+1)*fac(e))*rec(i-1,n-e)
                for e in range(1,min(q-1,n-i+1)+1)),F(0))
    return F((q*(q*q-1))**m*fac(m),fac(m+2))*sum(
            F(fac(m+r),fac(r))*rec(r,m)for r in range(1,m+1))
def row(s,p):
    v=[1]
    for a in s:v=[u*w%p for u in v for w in ((1,a)if a<p else(0,1))]
    return v
def treecheck(A,p):
    n=len(A);m=len(A[0])
    S={}
    for j,c in enumerate(zip(*A)):
        U=frozenset(i for i,x in enumerate(c)if x!=c[0])
        S.setdefault(U,[]).append(j)
    assert frozenset(range(1,n))in S
    for U,J in S.items():
        assert all(U<=T or T<=U or not U&T for T in S)
        C=[T for T in S if T<U and not any(T<B<U for B in S)]
        C.extend(frozenset([v]) for v in U-frozenset().union(*C))
        assert len(C)==len(J)+1
        for j in J:
            assert all(len({A[v][j]for v in T})==1 for T in C)
            assert len({a[j]for a in A})==len(C)+1
            if j!=J[0]:
                assert rank([row([a[J[0]],a[j]],p)for a in A],p)==3
    return len(S)
def projective(q,m):
    points=list(product(range(q+1),repeat=m))
    vec=[row(t,q) for t in points]
    if q==2:vec=[sum(c<<i for i,c in enumerate(r))for r in vec]
    rk=binary if q==2 else lambda B:rank(B,q)
    z=[0]*(m+1)
    for J in combinations(range(len(points)),m+2):
        B=[vec[i]for i in J]
        if rk(B)!=m+1:continue
        A=[points[i]for i in J]
        if any(len(set(a))<3 for a in zip(*A)):continue
        if any(rk(B[:i]+B[i+1:])!=m+1 for i in range(m+2)):continue
        z[treecheck(A,q)]+=1
    assert sum(z)==formula(m,q),(m,q,z,formula(m,q))
    return dict(q=q,m=m,examined=comb(len(points),m+2),circuits=sum(z),byVertices=z[1:])
def powers(C,p):
    B=[(1,)*len(C[0])]
    for x in C:B+= [tuple(a*b%p for a,b in zip(x,r))for r in B]
    return B
def ind(c):return [tuple(int(x==j)for x in c)for j in sorted(set(c))]
def linked(u,v,p):
    return (len(set(zip(u,v)))==len(set(u))==len(set(v)) and
            rank(powers([u,v],p),p)<=3)
def affine(p,n,m):
    cols=[(0,)+x for x in product(range(p),repeat=n-1)
          if next((u for u in x if u),0)==1]
    pairs={}
    for u,v in combinations_with_replacement(cols,2):
        pairs[u,v]=pairs[v,u]=(rank(powers([u,v],p),p)<=3,linked(u,v,p))
    tested=eq=0;images={}
    for C in combinations_with_replacement(cols,m):
        tested+=1
        sizes=[sum(pairs[u,v][1]for v in C)for u in C]
        pred=all(len(set(u))>=k+2 for u,k in zip(C,sizes)) and all(pairs[u,v][0]for u,v in combinations(C,2))
        B=base(powers(C,p),p)
        if len(B)!=m+1:
            assert not pred
            continue
        dims=[rank(B+ind(u),p)-len(B)for u in C]
        assert pred==all(dims)
        if not pred:continue
        eq+=1
        assert dims==[len(set(u))-1-k for u,k in zip(C,sizes)]
        null=n-rank(B+sum([ind(u)for u in C],[]),p)
        assert null==n-len(set(zip(*C)))
        images[null]=images.get(null,0)+1
    return dict(p=p,n=n,m=m,examined=tested,equality=eq,hidden={str(x):v for x,v in images.items()})
def joined(h):
    A=list(permutations(range(3)));Q=A;p=101
    for z in range(1,h):A=[t+Q[0]for t in A[1:]]+[A[0]+u for u in Q[1:]]
    B=[row(t,p)for t in A]
    assert len(B)==4*h+2 and rank(B,p)==4*h+1
    assert all(rank(B[:i]+B[i+1:],p)==len(B)-1 for i in range(len(B)))
    C=list(zip(*A))
    bad=[(i,j)for i,j in combinations(range(len(C)),2) if rank(powers([C[i],C[j]],p),p)==4]
    assert len(bad)==3*h and all(i//3==j//3 for i,j in bad)
    cover=min(k for k in range(3*h+1)if any(all(i in S or j in S for i,j in bad)
                                      for S in combinations(range(3*h),k)))
    assert cover==2*h
    return dict(h=h,records=len(A),rank=len(A)-1,badPairs=bad,deletions=cover)
def main():
    if not __debug__:raise RuntimeError('enable assertions')
    z=dict(projective=[projective(q,m)for q,m in [(2,1),(2,2),(2,3),(3,2),(5,2)]],
           affine=[affine(*a)for a in [(3,5,2),(3,5,3),(5,5,2),(7,4,2),(5,4,3)]],
           sharp=[joined(h)for h in range(1,4)])
    path=Path(__file__).resolve().parent/'expected'/'segre.json'
    raw=json.dumps(z,sort_keys=True,indent=2)+'\n'
    assert raw==path.read_text(encoding='utf8')
    print('PASS',sum(a['examined']for a in z['projective']),'projective subsets,',
         sum(a['examined']for a in z['affine']),'normalized column families,',
         sum(a['circuits']for a in z['projective']),'trees, joined triangles through h=3')
if __name__=='__main__':main()
