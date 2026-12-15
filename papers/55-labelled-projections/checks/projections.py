"""Exact finite diagnostics for ACR-P01, P02, P00b and P00c.
Python 3.10+ with the standard library. Run without -O.
"""
from collections import Counter
from functools import lru_cache
from itertools import product,combinations
from math import comb,gcd,factorial
from fractions import Fraction
import sys

if not __debug__:
    raise RuntimeError("Checks need assertions")


def bounds():
    cases=0
    for r in range(4,81):
        for k in range(3,r):
            b=comb(r,k)
            g=Fraction(b*k-r,b-1)
            assert r-g == b*(k-g)
            assert r-g > Fraction(r,2**(k-1))
            for j in range(k,r+1):
                margin=(j-g)-comb(j,k)*(k-g)
                assert margin >= 0 and (margin==0) == (j in (k,r))
                assert (b-comb(j,k))*(k-g)-(r-j) == margin
                cases+=1
            if k==r-1:
                assert g/(r-g)==r-2
    print('Exact covering inequalities for r up to 80:',cases)


def code(q,r,k,D):
    assert gcd(q,factorial(r))==1
    assert not any((x+z-2*y)%q==0 and len({x,y,z})>1
                   for x,y,z in product(D, repeat=3))
    C=set()
    for c in product(*([range(q)]*(k-1)+[D])):
        C.add(tuple(sum(a*pow(x,i,q) for i,a in enumerate(c))%q for x in range(1,r+1)))
    assert len(C)==q**(k-1)*len(D)
    I=list(combinations(range(r),k))
    projections=[{tuple(w[i] for i in J) for w in C} for J in I]
    assert all(len(S)==len(C) for S in projections)
    def passes(w):
        return all(tuple(w[i] for i in J) in S for J,S in zip(I,projections))
    accepted=set(w for w in product(range(q),repeat=r) if passes(w))
    assert accepted == C
    print(f'Coarse groups q={q}, r={r}, k={k}. Scanned {q**r} tuples, {len(C)} pass, zero false tuples.')


def withholding():
    # Three 2-by-2-by-2 slices. A slice mask has one bit per row.
    # The full four-dimensional table uses slices at bit positions 0,8,16.
    def side(s):
        return tuple(sum((s>>i)&1 for i in range(8) if i&~(1<<j)==a)
                     for j in range(3) for a in range(8) if not (a>>j)&1)
    def face(T):
        return tuple(sum((T>>(8*z+i))&1 for z in range(3)) for i in range(8))
    by_side={}
    for s in range(256):
        by_side.setdefault(side(s),[]).append(s)
    pools=[by_side[side(s)] for s in range(256)]
    @lru_cache(maxsize=None)
    def fibre(T):
        choices=[pools[(T>>(8*z))&255] for z in range(3)]
        out=[]
        for a,b,c in product(*choices):
            Y=a+(b<<8)+(c<<16)
            if face(Y)==face(T):out.append(Y)
        return tuple(out)
    E=sum(1<<i for i in range(8) if i.bit_count()%2==0)
    O=255^E
    for masks,answer in [((E,O,O),(3,7,11)), ((E,O,255),(2,7,15))]:
        X=sum(a<<(8*i) for i,a in enumerate(masks))
        F=fibre(X)
        M=X.bit_count()
        ok=Counter()
        blocked=0
        U=X
        while True:
            V=X^U
            test=sum(Y&V == V for Y in F)
            sub=fibre(U)
            residual=sum(Y&V==0 for Y in sub)
            assert residual==test
            if len(sub)>test:
                blocked+=1
            if test==1:ok[U.bit_count()]+=1
            if not U:break
            U=(U-1)&X
        wall=max(t for t in range(M+1) if ok[t]==comb(M,t))
        best=max(ok)
        assert (len(F),wall,best)==answer
        prefix=[Fraction(ok[t],comb(M,t)) for t in range(M+1)]
        assert all(a>=b for a,b in zip(prefix,prefix[1:]))
        print(f'X masks {masks}. M={M}, L={len(F)}, R_all={wall}, R_best={best}.')
        print('  Random prefix survival probabilities:',', '.join(map(str,prefix)))
        print('  Subsets whose count changes if disclosed rows can be reused:',blocked)
        if masks[2]==255: assert blocked>0


if __name__=='__main__':
    print('Python',sys.version.split()[0])
    bounds()
    code(25,4,3,[0,1,3,4])
    code(11,5,3,[0,1,3,4])
    code(7,5,4,[0,1])
    code(7,6,3,[0,1])
    withholding()
    print('PASS')
