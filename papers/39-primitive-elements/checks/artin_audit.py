"""Independent check of the three sextic field certificates.
No logarithms, no table of all field elements and no Lucas certificates.
Use ordinary python -B checks/artin_audit.py next to artin_lines.py.
"""
from math import isqrt,gcd
from pathlib import Path
import json
if not __debug__:raise RuntimeError("Assertions must be enabled.")

def prime_divisors(n,v):
    assert v==sorted(set(v))
    for r in v:
        assert r>1 and n%r==0
        assert r==2 or r%2 and all(r%k for k in range(3,isqrt(r)+1,2))
        while n%r==0:n//=r
    assert n==1

def check(p,row):
    h=p**6-1
    M=p**(6*p)-1
    L=M//h
    v=row['L_factors']
    prime_divisors(L,v)
    w={3:[2,7,13],5:[2,3,7,31],11:[2,3,5,7,19,37]}[p]
    prime_divisors(h,w)
    assert gcd(h,L)==1
    B=row['B']
    f=[(B//p**i)%p for i in range(6)]
    assert B<p**6
    zero=(0,)*6
    one=(1,)+(0,)*5
    t=(0,1)+(0,)*4
    def add(x,y):return tuple((a+b)%p for a,b in zip(x,y))
    def mul(x,y):
        z=[0]*11
        for i,a in enumerate(x):
            for j,b in enumerate(y):z[i+j]+=a*b
        for k in range(10,5,-1):
            for j,b in enumerate(f):z[k-6+j]-=z[k]*b
        return tuple(a%p for a in z[:6])
    def power(x,n):
        a=one
        while n:
            if n%2:a=mul(x,a)
            n//=2;x=mul(x,x)
        return a
    assert power(t,h)==one and all(power(t,h//r)!=one for r in w)
    def minimal(e):
        a=power(t,e)
        g=[one];conj=set()
        for _ in range(6):
            conj.add(a)
            z=[zero]+g
            for j,x in enumerate(g):
                z[j]=add(z[j],mul(x,tuple(-y for y in a)))
            g=z;a=power(a,p)
        assert len(conj)==6 and a==power(t,e)
        assert all(x[1:]==zero[1:] for x in g)
        assert g[5][0]==p-1
        return [x[0] for x in g]
    def substitute(g):
        # g(X^p-X), coefficients in ascending order.
        a=[1]
        for c in g[-2::-1]:
            b=[c]+[0]*(len(a)+p-1)
            for i,x in enumerate(a):
                b[i+1]-=x;b[i+p]+=x
            a=[x%p for x in b]
        assert len(a)==6*p+1 and a[-1]==1
        return a[:-1]
    def tests(fx):
        d=len(fx)
        # Pack 16-bit limbs. The raw product has coefficients at most
        # d(p-1)^2. Add at most d-1 multiples of reduced monomials to
        # the low part, still below the limb base.
        assert 2*d*(p-1)**2<65536
        def pack(a):return sum(x<<(16*i) for i,x in enumerate(a))
        rt=[];z=[-c%p for c in fx]
        for j in range(d-1):
            rt.append(pack(z))
            z=[(a-z[-1]*b)%p for a,b in zip([0]+z[:-1],fx)]
        low=(1<<(16*d))-1
        def mult(x,y):
            a=x*y
            b=a&low;a>>=16*d
            for c in rt:
                b+=((a&65535)%p)*c
                a>>=16
            assert not a and b<=low
            return pack(((b>>(16*i))&65535)%p for i in range(d))
        x=65536;pw=[x]
        for i in range(1,M.bit_length()):pw.append(mult(pw[-1],pw[-1]))
        def xp(n):
            b=1
            while n:
                b=mult(b,pw[(n&-n).bit_length()-1]);n&=n-1
            return b
        assert xp(h+1)==x+1 and xp(M)==1
        assert all(xp(M//r)!=1 for r in v)
    alive=range(h)
    for e,count in row['exponent_and_new_scales']:
        tests(substitute(minimal(e)))
        # Check prime by prime, instead of asking for a gcd.
        rem=[a for a in alive if any((p*a+e)%r==0 for r in w)]
        assert len(alive)-len(rem)==count
        alive=rem
    assert not alive
    print('Independent power and coverage tests passed:',p,flush=True)
if __name__=='__main__':
    rows=json.loads((Path(__file__).resolve().parent/'expected'/'artin_lines.json').read_text(encoding='utf-8'))
    for p in (3,5,11):check(p,rows[str(p)])
