"""Exact checks for the coefficient, digit recurrences and shear identities.
Python 3.10+, standard library. No enumeration is used in the theorem.
"""
from fractions import Fraction as F
from math import gcd
from itertools import product
from random import Random
from pathlib import Path
import json,sys
BASE=Path(__file__).resolve().parent
def exact():
    a=F(1835,1000)
    assert a**8>2**7 and a**3<a*a+a+1
    assert F(356,1000)<2*(F(3,17)+F(3,17)**3/3)
    coeff=16+F(17,8)*F(8,7)
    c=7+F(17,8)+F(15,7)
    d=6+F(17,8)*F(6,7)+F(15,7)
    assert (coeff,c,d)==(F(129,7),F(631,56),F(279,28))
    slack=[F(356,1000)*x-y for x,y in zip((52,32,28),(coeff,c,d))]
    assert min(slack)>0
    assert 2+F(5,4)+1==2*F(17,8)
    assert F(7,5)==1+F(6,15)
    return {"coefficient":str(coeff),"constant_real":str(c),
            "constant_integer":str(d),"positive_margins":[str(v) for v in slack]}
def weights(k):
    w=[1]
    for j in range(1,k):w.append(sum(w[-3:]))
    return w
def digits():
    examples=[]
    for L in range(1,1025):
        k=1+(8*L+6)//7
        w=weights(k)
        assert sum(w)>=2**L
        assert 7*(k-1)-8*L in range(7)
        if L<=14:
            a=1
            for x in w:a|=a<<x
            assert a==(1<<(1+sum(w)))-1
            assert a.bit_length()>=2**L
        if L in (1,2,4,8,16,32,64):
            examples.append([L,k,sum(w)])
    return examples
def mask_trial(m,k,rng):
    w=weights(k)
    R=[rng.randrange(m) for i in w]
    V=[rng.randrange(m) for i in w]
    T=[(v+R[l]-sum(R[l+1:l+4]))%m for l,v in enumerate(V)]
    out=[0]*k
    for l in reversed(range(k)):
        out[l]=(T[l]-V[l]+sum(out[l+1:l+4]))%m
    assert R==out
    assert sum(x*(t-v)for x,t,v in zip(w,T,V))%m==R[0]
def forms(A,m,r):
    return tuple(sum(a[i]*v for a,v in A.items())%m for i in range(r))
def shear(m,r,rng):
    G=list(product(range(m),repeat=r))
    X={a:rng.randrange(m)for a in G}
    Y={a:rng.randrange(m)for a in G}
    P=forms(X,m,r)
    W=forms({a:(X[a]+Y[a])%m for a in G},m,r)
    actions=[(0,r-1)]+[(i,i+1)for i in range(r-1)]
    for i,j in actions:
        def transform(a):
            b=list(a);b[j]=(b[j]+a[i])%m
            return tuple(b)
        x={transform(a):v for a,v in X.items()}
        y={transform(a):v for a,v in Y.items()}
        assert len(x)==len(y)==len(G)
        for raw,addend in [(Y,P[i]),(y,W[i])]:
            s=forms({a:(x[a]+raw[a])%m for a in G},m,r)
            t=list(W);t[j]=(W[j]+addend)%m
            assert s==tuple(t)
    return len(G)
def entropy_check():
    # Tiny exact distribution with a non-uniform and non-binary first summand.
    from collections import Counter
    from math import log2
    def H(C):
        n=sum(C.values())
        return sum(v*log2(n/v) for v in C.values())/n
    results=[]
    for m,r in [(2,4),(3,3),(4,3),(6,2)]:
        g=list(product(range(m),repeat=r))
        a={tuple([0]*r):1}
        for x in g:
            b=Counter()
            for y,v in a.items():
                b[y]+=5*v
                b[tuple((i+j)%m for i,j in zip(x,y))]+=v
            a=b
        def proj(k):
            out=Counter()
            for x,v in a.items():out[x[:k]]+=v
            return out
        h=[H(proj(k)) for k in range(r+1)]
        inc=[h[i+1]-h[i]for i in range(r)]
        assert all(inc[i-1]+1e-12>=inc[i]for i in range(1,r))
        for k in range(r-1):
            parts={}
            for x,v in proj(k+2).items():
                assert proj(k+2)[x[:k]+(x[-1],(x[-1]+x[-2])%m)]==v
                parts.setdefault((x[:k],(x[-1]+x[-2])%m),Counter())[x[-2]]+=v
            d=0.0
            for c in parts.values():
                u=Counter()
                for i,p in c.items():
                    for j,q in c.items():u[(i-j)%m]+=p*q
                d+=(H(u)-H(c))*sum(c.values())/sum(a.values())
            assert 0-1e-11<=d<=3*(inc[k]-inc[k+1])+1e-11
        results.append([m,r,[round(t,9)for t in inc]])
    return results
def main():
    rng=Random(1452104)
    mods=[2,3,4,6,8,9,10,12,16,21,25,27,30,49,64,100,101,256,999]
    for m in mods:
        for k in range(3,66):mask_trial(m,k,rng)
    cs=[[m,r,shear(m,r,rng)]for m,r in [(2,16),(3,6),(4,4),(5,3),(6,3),(9,3),(10,3),(12,3)]]
    result=dict(final=exact(),digit_samples=digits(),mask_trials=len(mods)*63,
                permutation_arrays=cs,conditional_examples=entropy_check())
    raw=json.dumps(result,indent=2,sort_keys=True)+'\n'
    target=BASE/'expected/shears.json'
    assert target.read_text(encoding='utf8')==raw
    print("PASS",result['final'],result["mask_trials"],"triangular maps and",len(cs),"array sizes")
if __name__=='__main__':main()
