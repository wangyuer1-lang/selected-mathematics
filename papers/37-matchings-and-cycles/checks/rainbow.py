"""Exact finite checks for marginal strength and large matchings. Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations, product, permutations
from collections import Counter
from math import prod, comb, lcm
from pathlib import Path
import json, sys

def subsets(A):
    return (B for i in range(len(A)+1) for B in combinations(A,i))
def disjoint(a,b):
    return all(x!=y for x,y in zip(a,b))
def uniform(words, weights, k, s):
    assert sum(weights)==1 and min(weights)>0
    for I in combinations(range(len(words[0])),s):
        counts=Counter()
        for w,v in zip(words,weights):
            counts[tuple(w[i] for i in I)]+=v
        assert len(counts)==k**s and set(counts.values())=={F(1,k**s)}
def examples():
    out={}
    for k in [2,3,5,7]:
        rows=[(y,)+tuple((x+a*y)%k for a in range(k)) for x,y in product(range(k),repeat=2)]
        uniform(rows,[F(1,k*k)]*len(rows),k,2)
        assert all(not disjoint(a,b) for a,b in combinations(rows,2))
        out[str(k)]=[k*k,k**(k-1),k**(k+1)]
        if k==3:
            full=list(product(range(k),repeat=k+1))
            for i,j in combinations(range(k+1),2):
                f=lambda a:Counter((w[i],w[j]) for w in a)
                assert f(full)==f(rows*9)
            assert all((i,)*4 in full for i in range(3))
    for k in [2,4,6,8,10]:
        rows=[(a,b,(-a-b)%k) for a,b in product(range(k),repeat=2)]
        uniform(rows,[F(1,k*k)]*len(rows),k,2)
        if k<=8:
            assert not any(len({(-a-b)%k for a,b in enumerate(v)})==k
                           for v in permutations(range(k)))
    return out

def avg(vals):
    a=list(vals)
    return sum(a,F())/len(a)
def check_update():
    # An asymmetric rational law. The two active sets overlap in three columns.
    P=[tuple(range(n)) for n in (3,4,3,2,3)]
    B=[(0,2),(0,1,3),(0,1,2),(0,1),(1,2)]
    request=(0,1,2,3)
    active=(0,1,2,4)
    def points(S,box):
        return [dict(zip(S,t)) for t in product(*(box[i] for i in S))]
    def weight(x):
        return 1+(x[0]+3*x[1]**2+x[2]*(1+2*x.get(3,1))+x.get(4,0))%7
    whole=points(request,P)
    Z=sum(map(weight,whole))
    def dens(S,z,box):
        m=sum(weight(x) for x in whole if all(
            x[i]==z[i] if i in S else x[i] in box[i] for i in request))
        return F(m*prod(len(P[i]) for i in request),Z*prod(len(box[i]) for i in request if i not in S))
    count=diag=cross=0
    for S in subsets(request):
        T=tuple(i for i in active if i in request and i not in S)
        Y=points(active,B)
        Q=list(subsets(T))
        for z in points(S,B):
            g=[]
            for y in Y:
                def term(R):
                    return F(sum((-1)**(len(R)-len(L))*(dens(S+L,z|{i:y[i] for i in L},B)-1)
                               for L in subsets(R)),prod(1-len(B[i]) for i in R))
                a=[term(R) for R in Q]
                g.append(a)
                post=[[t for t in x if t!=y.get(i)] for i,x in enumerate(B)]
                if all(z[i] in post[i] for i in S):
                    assert sum(a)==dens(S,z,post)-1
                    count+=1
            baseline=avg(sum(a)**2 for a in g)
            assert baseline==sum(avg(a[r]**2 for a in g) for r in range(len(Q)))
            diag+=1
            if not S or S==(3,):
                W=list(map(weight,Y))
                actual=sum(w*sum(a)**2 for a,w in zip(g,W))/sum(W)
                diff=F()
                for r,R in enumerate(Q):
                    for v,V in enumerate(Q):
                        U=sorted(set(R)|set(V))
                        key=lambda y:tuple(y[i] for i in U)
                        hist=Counter()
                        for y,w in zip(Y,W):hist[key(y)]+=w
                        diff+=avg(a[r]*a[v]*(F(hist[key(y)]*len(hist),sum(W))-1)
                                  for a,y in zip(g,Y))
                        cross+=1
                assert actual==baseline+diff
    return dict(deleted_densities=count,independent_squares=diag,nonuniform_cross_terms=cross)

def reweight():
    # Each block contains one copy of each nonzero binary word of length 9.
    # On a function a+b*K(.,0), H=I-G maps (a,b) to (-a,a+(D-1)*b)/(n-1).
    d=9
    n=2**d
    D=1+d+comb(d,2)
    L=(8*D-1).bit_length()
    assert F(D+1,n-1)<F(1,8)
    kernel=lambda x:1+(d-2*sum(x))+((d-2*sum(x))**2-d)//2
    def plus(u,v):
        return u[0]+v[0],u[1]+v[1]
    def apply(u,m=1):
        a,b=u
        for _ in range(m):a,b=F(-a,n-1),F(a+(D-1)*b,n-1)
        return a,b
    r=(0,0);base=[]
    for i in range(1,L+1):
        v=plus((F(2**(L-i),2**L-1),0),r)
        base.append(v)
        r=apply(v)
    h1=apply((1,0),L);h2=apply((0,1),L)
    assert h2[0]==0
    a=r[0]/(1-h1[0]);b=(r[1]+a*h1[1])/(1-h2[1])
    assert plus(apply((a,b),L),r)==(a,b)
    words=list(product(range(2),repeat=d))[1:]
    weights=[F()]*len(words)
    for i,v in enumerate(base):
        a0,b0=plus(v,apply((a,b),i))
        block=[(a0+b0*kernel(x))/(n-1) for x in words]
        assert min(block)>0
        weights=[w+z for w,z in zip(weights,block)]
    uniform(words,weights,2,2)
    total=lcm(*(v.denominator for v in weights))
    hist=Counter(int(v*total) for v in weights)
    return dict(words=len(words),blocks=L,integer_total=total,
                multiplicity_histogram=sorted([k,v] for k,v in hist.items()))

if __name__=='__main__':
    data={'arrays':examples(),'deletion':check_update(),'reweighting':reweight()}
    out=Path(__file__).resolve().parent/'expected'/'rainbow.json'
    assert data==json.loads(out.read_text(encoding='utf-8'))
    print('PASS',data)
