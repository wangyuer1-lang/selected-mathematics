"""Finite checks for the even-cycle argument. Standard library, no file writes.
The probabilities in the theorem are asymptotic. These exact counts only test
the bookkeeping for orbits and complements at small lengths.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
from sets import rot, inverse, require
from masks import autoc, mask


def bitwords(n):
    # Generate the lexicographic minima among shifts directly by periodic prefixes.
    a=[0]*(n+1)
    def visit(t,p):
        if t>n:
            if n%p==0:
                yield sum(a[i]<<(n-i) for i in range(1,n+1)),p
        else:
            a[t]=a[t-p]
            yield from visit(t+1,p)
            if a[t-p]==0:
                a[t]=1
                yield from visit(t+1,t)
    yield from visit(1,1)


def counts(n):
    k=n//2
    # Canonical representatives under shifts and reversal. For unbalanced
    # sizes process the smaller weight and also count its complement.
    hist={}
    missing_complement=0
    for x,period in bitwords(n):
        s=x.bit_count()
        if s>k:
            continue
        u=inverse(x,n)
        y=min(rot(u,j,n) for j in range(period))
        if y<x:
            continue
        orbit_size=period*(1+(y!=x))
        key=bytes((s,)+autoc(x,n))
        summ=hist.setdefault(key,[0,0,0])
        summ[0]+=orbit_size
        summ[1]+=1
        if s==k:
            c=((1<<n)-1)^x
            sc= min(rot(c,j,n) for j in range(period))
            rc= min(rot(inverse(c,n),j,n) for j in range(period))
            comp=min(sc,rc)
            summ[2]+=int(comp>=x)
            if comp==x:
                missing_complement+=orbit_size
    total=balanced=spin=binary=unbalanced_bad=two_central=central_bad=0
    for rec,(weight,orbits,signed_orbits) in hist.items():
        same=rec[0]==k
        mult=1 if same else 2
        total+=weight*mult
        if same:
            balanced+=weight
            two_central+=weight*(orbits==2 and signed_orbits==1)
            central_bad+=weight*(signed_orbits>1)
        else:
            unbalanced_bad+=weight*mult*(orbits>1)
        spin+=weight*mult*((signed_orbits if same else orbits)>1)
        binary+=weight*mult*(orbits>1)
    require(total==2**n and balanced==comb(n,k),"mass")
    require(spin==central_bad+unbalanced_bad,"signed ambiguity")
    require(balanced-missing_complement<=binary<=balanced+spin,"sandwich")
    require(missing_complement<=2*n*(2**k),"motion to complement")
    require(two_central<=balanced-central_bad<=two_central+missing_complement,"balance")
    return dict(length=n,total=total,balanced=balanced,balanced_to_own_complement=missing_complement,
                balanced_two_classes_only=two_central,balanced_other_signed_ambiguity=central_bad,
                unbalanced_ambiguous=unbalanced_bad,spin_ambiguous=spin,binary_ambiguous=binary)


def cross(a,b,eps):
    m=len(a)
    return tuple(sum(a[i]*b[(i+t)%m]*(eps if i+t>=m else 1)
                     for i in range(m)) for t in range(m))


def identities():
    full=flips=0
    for m in range(2,7):
        for x in range(1<<(2*m)):
            X=tuple(2*(x>>i&1)-1 for i in range(2*m))
            Z=tuple((X[i]+X[i+m])//2 for i in range(m))
            W=tuple((X[i]-X[i+m])//2 for i in range(m))
            a=cross(Z,Z,1)
            b=cross(W,W,-1)
            c=cross(X,X,1)
            require(all(c[i]==2*(a[i]+b[i]) and c[i+m]==2*(a[i]-b[i]) for i in range(m)),"split")
            require(b[0]==mask(x,m).bit_count(),"opposite support")
            full+=1
        for y in product((-1,0,1),repeat=m):
            T=[i for i,z in enumerate(y) if z]
            V=[int(bool(z)) for z in y]
            for f in range(1<<len(T)):
                A=[0]*m
                for i,j in enumerate(T):
                    A[j]=f>>i&1
                a=tuple(A[i]*y[i] for i in range(m))
                b=tuple(y[i]-a[i] for i in range(m))
                y1=tuple(b[i]-a[i] for i in range(m))
                s=[(l+r)%2 for l,r in zip(cross(A,V,1),cross(V,A,1))]
                for e in (-1,1):
                    B=[l+r for l,r in zip(cross(a,b,e),cross(b,a,e))]
                    require([l-r for l,r in zip(cross(y,y,e),cross(y1,y1,e))]==[2*v for v in B],"flip")
                    require(s==[v%2 for v in B],"mod two")
                    flips+=1
    return dict(all_even_inputs_through_12=full,all_ternary_flips_both_wraps=flips)


def numeric():
    # Prove H2(p)<q by taking a common integral power.
    def entropy(a,b,num,den):
        require(b**(b*den)<(a**a*(b-a)**(b-a))**den * 2**(num*b),"H")
    entropy(1,12,5,12)
    entropy(1,5,722,1000)
    entropy(1,4,8113,10000)
    # F(a)>f is equivalent to 1+3*2^(-2b/a) < 4*2^(-4f/a).
    # Bound both powers by rational dyadic intervals, using only integers.
    def root(t):
        den=1<<40
        l,h=0,den
        while l+1<h:
            q=(l+h)//2
            if q**t.denominator*2**t.numerator<=den**t.denominator:
                l=q
            else:
                h=q
        return F(l,den),F(h,den)
    for a,f in [(F(8,100),F(39,1000)),(F(13,100),F(62,1000)),(F(1,4),F(74,1000))]:
        require(1+3*root((1-2*a)/a)[1]<4*root(4*f/a)[0],"rate")
    return dict(strict_entropy_checks=3,strict_projection_checks=3)


def run():
    return dict(constants=numeric(),identities=identities(),orbits=[counts(n) for n in range(4,23,2)])


if __name__=="__main__":
    import json
    print(json.dumps(run(),indent=2))
