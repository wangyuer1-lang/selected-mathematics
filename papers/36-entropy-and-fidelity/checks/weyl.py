"""Finite checks for Weyl sum fibres and stabilizer fidelity.
The binary transform uses Gaussian integers via built-in complex arithmetic.
The stated size bounds keep every real and imaginary integer below 2^53.
For odd primes we use cyclotomic vectors with integer coefficients.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import log2, isqrt
from pathlib import Path
from random import Random
import json,sys
BASE=Path(__file__).resolve().parent
def parity(a):return a.bit_count()&1
def sym(x,y,D):return parity((x&(y//D))^(y&(x//D)))
def twist(x,y,D):return (-1)**parity((x//D)&y)
def n2(v):
    assert v.real==int(v.real)and v.imag==int(v.imag)and abs(v)<2**52
    return int(v.real)**2+int(v.imag)**2
def coeff(u,v):
    D=len(u)
    return [sum(u[j]*v[j^(x%D)].conjugate()*(-1)**parity((x//D)&j)
                for j in range(D))for x in range(D*D)]
def H(A):
    t=sum(A)
    return sum(w*log2(t/w)for w in A if w)/t
def walsh(A):
    D=len(A)
    out=list(A)
    r=1
    while r<D:
        for i in range(0,D,2*r):
            for j in range(i,i+r):
                u,v=out[j],out[j+r]
                out[j]=u+v;out[j+r]=u-v
        r*=2
    return out
def fibre(u,v,k,etas):
    D=len(u);V=range(D*D);l=k-1
    a=coeff(u,v);mask=D-1
    assert max(map(abs,a))<100 and 100**k*D**(2*l)<2**52
    C=list(product(V,repeat=l))
    nonempty=0
    for eta in etas:
        G=[]
        for x in C:
            b=0;t=1
            for z in x:
                t*=a[z]*twist(z,z,D)*twist(b,z,D);b^=z
            t*=twist(b,eta,D)*a[b^eta]
            G.append(t)
        w=list(map(n2,G))
        if sum(w):
            nonempty+=1
            assert sum(x>0 for x in w)>=D**l
            assert H(w)+1e-12>=l*log2(D)
        Fg=walsh(G)
        for y,b in zip(C,Fg):
            z=[D*(j&mask)+j//D for j in y]
            prev=0;t=1
            for j in z+[eta]:
                t*=a[prev^j];prev=j
            assert n2(b)==(D**(2*l))*n2(t)
    return [D,k,len(etas),nonempty]
def subspaces(D):
    found={frozenset([0])}
    layer=list(found)
    while layer:
        A=layer.pop()
        for j in range(1,D*D):
            if j in A:continue
            B=A|{j^x for x in A}
            if B not in found:
                found.add(B);layer.append(B)
    return sorted(found,key=lambda A:(len(A),sorted(A)))
def eigen_fidelity(a,n,L,D):
    # Expand the rank-one simultaneous spectral projectors.
    ALL={0:1};basis=[]
    for x in sorted(L):
        if x in ALL:continue
        basis.append(x)
        b=1j if twist(x,x,D)==-1 else 1
        ALL.update({j^x:c*b*twist(j,x,D)for j,c in ALL.items()})
    high=0
    for ss in product([1,-1],repeat=len(basis)):
        block={0:1}
        for x,t in zip(basis,ss):
            e=t*(1j if twist(x,x,D)==-1 else 1)
            block.update({j^x:c*e*twist(j,x,D)for j,c in block.items()})
        h=sum(c*a[j]for j,c in block.items())
        assert not h.imag and h.real>=0 and h.real==int(h.real)
        high=max(high,int(h.real))
    return F(high,D*n)
def quantum(u,spaces):
    D=len(u);V=range(D*D);a=coeff(u,u);n=sum(n2(t)for t in u)
    sq=list(map(n2,a));p=[F(x,D*n*n)for x in sq];f=[x*D for x in p]
    assert sum(p)==1 and f[0]==1
    for z in V:assert sum(p[j]*(-1)**sym(j,z,D)for j in V)==f[z]
    gam=sum(x*x for x in f)/D
    T=sum(x**3 for x in f)/D
    assert gam**2<=T<=gam<=1
    scores=[]
    for W in spaces:
        w=sum(p[x]for x in W)
        score=D*w*w/len(W)
        scores.append(score)
        rad=[x for x in W if all(not sym(x,y,D) for y in W)]
        assert (D*w)**2<=len(W)*len(rad)
    ideal=max(scores)
    lag=[L for L in spaces if len(L)==D and all(not sym(x,y,D) for x in L for y in L)]
    mass=max(sum(p[x]for x in L)for L in lag)
    Fmax=max(eigen_fidelity(a,n,L,D)for L in lag)
    assert Fmax>=mass>=ideal>=T**25/gam**24>=max(T**13,gam**26)
    assert log2(mass)+9*(H(p)-log2(D))>=-1e-11
    # A second computation of the triple statistic and the posterior estimates.
    r=[[p[x]*p[y]*f[x^y]for y in V]for x in V]
    assert sum(sum(A)for A in r)==T
    R=[sum(A)/T for A in r];h=H(R)
    av=0;double=0
    for q,A in zip(R,r):
        if not q:continue
        av+=float(q)*H(A)
        A=[float(x) for x in A]
        double+=float(q)*(H([sum(A[x]*A[x^z]for x in V) for z in V])-H(A))
    i=h-av
    aa=sum(float(z)*log2(z/q)for z,q in zip(R,p)if z)
    b=-sum(float(z)*log2(q)for z,q in zip(R,f)if z)
    assert abs(-log2(T)-2*aa-b-i)<1e-10 and aa+b>=-log2(gam)-1e-10
    assert av>=log2(D)-1e-10 and double<=3*i+1e-10
    w=[sum(bool(a[x]and a[x^z])for x in V)for z in V]
    assert min(n for n in w if n)>0 and min(n for n in w if n)>=D
    return [D,len(spaces),len(lag),sum(map(bool,a)),min(t for t in w if t),
            str(gam),str(T),str(ideal),str(mass),str(Fmax)]
def odd(p,u,v):
    # Real integer vectors. A coefficient vector represents sum_j a[j]*zeta^j
    # in Z[zeta_p]. Canonical form kills the last coefficient.
    V=list(product(range(p),repeat=2))
    def red(A):return tuple(y-A[-1]for y in A)
    zero=tuple([0]*p)
    def rot(A,k):return tuple(A[(j-k)%p]for j in range(p))
    def mul(A,B):
        return red([sum(A[j]*B[(t-j)%p]for j in range(p))for t in range(p)])
    def ab(A):return mul(A,[A[-j]for j in range(p)])
    def a(x,y):
        b=[0]*p
        for j in range(p):b[y*j%p]+=u[j]*v[(j+x)%p]
        return red(b)
    A={z:a(*z)for z in V}
    assert all(red(rot(A[z],0))==A[z]for z in V)
    counts=[]
    for j,k in V:
        # P_(x,y)^* P_(j,k) = zeta^(y*(x-j)) P_(j-x,k-y).
        g=[rot(mul(A[x,y],A[(j-x)%p,(k-y)%p]),(x-j)*y) for x,y in V]
        occ=sum(red(t)!=zero for t in g)
        counts.append(occ)
        assert not occ or occ>=p
        for r,s in V:
            a1=red(list(map(sum,zip(*(rot(t,s*x-r*y)for t,(x,y)in zip(g,V))))))
            a2=mul(A[-r%p,-s%p],A[(j+r)%p,(k+s)%p])
            assert ab(a1)==tuple((p*p)*v for v in ab(a2))
    return [p,sum(bool(k)for k in counts),min(k for k in counts if k)]
def interval(m):
    N=isqrt(m)
    s=0
    for a in range(1-N,N):
        k=N-abs(a)
        s+=sum((k-abs(b))**2 for b in range(1-k,k))
    assert 3*s==N**4+2*N*N
    assert max(F(((N-1)//(m//h)+1)**2,h*N)for h in range(1,m+1)if m%h==0)==F(1,N)
def main():
    rng=Random(261214)
    rows=[];pairs=[];total=0
    for D in [2,4,8]:
        W=subspaces(D)
        examples=[[1]+[0]*(D-1),[1]*D,list(range(D))]
        examples.extend([[complex(rng.randrange(-1,2),rng.randrange(-1,2))
                          for _ in range(D)]for _ in range(5)])
        for u in examples:
            if any(u):
                rows.append(quantum(u,W));total+=1
        for i in [0,2,3]:
            u,v=examples[i],examples[(i+1)%len(examples)]
            assert any(u)and any(v)
            pairs.append(fibre(u,v,2,range(D*D)))
            pairs.append(fibre(u,v,3,range(min(D*D,5))))
    oddrows=[odd(3,[1,1,0],[2,-1,1]),odd(5,[1,0,0,0,0],[1,0,0,0,0]),
             odd(5,[1,-1,2,0,1],[0,3,1,-1,1]),odd(7,[1,0,2,0,1,0,0],[1,1,0,1,0,1,0])]
    for m in range(16,2049):interval(m)
    out={'columns':['D','subspaces','Lagrangians','support','min_fibre','purity','T','score','mass','F'],
         'pure':rows,'binary_cross_fibres':pairs,'prime_cross_fibres':oddrows,'intervals':2033}
    path=BASE/'expected/weyl.json'
    raw=json.dumps(out,indent=2,sort_keys=True)+'\n'
    assert path.read_text(encoding='utf8')==raw
    print("PASS",total,"pure states;",len(pairs),"binary fibre runs;",len(oddrows),
          "odd-prime runs; 2033 interval identities")
if __name__=="__main__":main()
