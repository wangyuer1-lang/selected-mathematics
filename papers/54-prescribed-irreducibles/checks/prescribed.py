"""Explicit initial coefficients in small extension fields.
This script checks every member of two toy lines and also constructs
the examples using the paper's sufficient field-size bounds.
No random choices are used. Run python -B checks/prescribed.py.
"""
import json
from pathlib import Path
from itertools import product
from math import comb
import sys
if not __debug__:raise RuntimeError("Assertions must be enabled.")

def factors(n):
    i=2
    while i*i<=n:
        if n%i==0:
            yield i
            while n%i==0:n//=i
        i+=1
    if n>1:yield n

def gf2mod(a,b):
    while a and a.bit_length()>=b.bit_length():
        a^=b<<(a.bit_length()-b.bit_length())
    return a

def gf2gcd(a,b):
    while b:a,b=b,gf2mod(a,b)
    return a

def gf2mul(a,b):
    s=0
    while b:
        s^=a*(b&-b)
        b&=b-1
    return s

def gf2power(a,j,b):
    y=1
    while j:
        if j&1:y=gf2mod(gf2mul(y,a),b)
        a=gf2mod(gf2mul(a,a),b)
        j>>=1
    return y

SQUARE=[sum(((j>>i)&1)<<(2*i)for i in range(8))for j in range(256)]
def square(a):
    return int.from_bytes(b''.join(SQUARE[b].to_bytes(2,'little')for b in a.to_bytes((a.bit_length()+7)//8,'little')),'little')

def verify_bin(P):
    m=P.bit_length()-1
    assert P&1 and m>1
    checks={m//j for j in factors(m)}
    a=2
    for i in range(1,m+1):
        a=gf2mod(square(a),P)
        if i in checks:assert gf2gcd(a^2,P)==1
    assert a==2

class E:
    def __init__(self,q,d):
        self.d=d;self.q=q;self.Q=q**d
        if q==2:
            self.gen=2
            self.modulus={3:11,4:19,8:0x11d,20:(1<<20)+9}[d]
            verify_bin(self.modulus)
            self.add=lambda a,b:a^b
            self.neg=lambda a:a
            self.mul=lambda a,b:gf2mod(gf2mul(a,b),self.modulus)
        else:
            assert (q,d)==(3,2)
            self.gen=4 # 1+i, i^2=-1
            self.add=lambda a,b:(a%3+b%3)%3+3*((a//3+b//3)%3)
            self.neg=lambda a:(-a)%3+3*((-(a//3))%3)
            self.mul=lambda a,b:(a%3*(b%3)-a//3*(b//3))%3+3*((a%3*(b//3)+a//3*(b%3))%3)
        assert self.power(self.gen,self.Q-1)==1
        assert all(self.power(self.gen,(self.Q-1)//p)!=1 for p in factors(self.Q-1))
    def power(self,a,m):
        if not a:
            assert m>=0
            return int(not m)
        if self.q==2:return gf2power(a,m%(self.Q-1),self.modulus)
        r=1
        for _ in range(m%(self.Q-1)):r=self.mul(a,r)
        return r
    def trace(self,h):
        a=0
        for i in range(self.d):
            a=self.add(a,h)
            h=self.power(h,self.q)
        assert 0<=a<self.q
        return a
    def preimage(self,tr,full):
        # Binary traces are linear. Find the first preimage without scanning a large field.
        if self.q==2:
            w=next(1<<i for i in range(self.d)if self.trace(1<<i))
            candidates=(i^((self.trace(i)^tr)*w)for i in range(self.Q))
        else:
            candidates=(i for i in range(self.Q) if self.trace(i)==tr)
        for a in candidates:
            if not full or all(self.power(a,self.q**(self.d//j))!=a for j in factors(self.d)):
                assert self.trace(a)==tr
                return a
        raise AssertionError("No trace preimage")

def hpoly(F,N,b):
    # h(T)=product over N conjugates, in E[alpha]/(alpha^N-c).
    assert (F.Q-1)%N==0 and len(b)<N
    P=[[1]+[0]*(N-1)]
    for i in range(N):
        basis=[]
        for j,f in enumerate([1]+list(b)):
            if not f:continue
            exponent=1-j
            shift=exponent%N
            val=F.power(F.gen,exponent//N+i*exponent*((F.Q-1)//N))
            val=F.neg(F.mul(val,f))
            basis.append((shift,val,F.mul(val,F.gen)))
        P.append([0]*N)
        for a in range(len(P)-1,0,-1):
            for d,v in enumerate(P[a-1]):
                if not v:continue
                for j,f,fc in basis:
                    t=(d+j)%N
                    P[a][t]=F.add(P[a][t],F.mul(v,fc if d+j>=N else f))
    assert all(not any(row[1:])for row in P)
    return [row[0]for row in P]

def product_E(F,a,b,cap=None):
    deg=len(a)+len(b)-2
    if cap is not None:deg=min(deg,cap)
    z=[0]*(deg+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j>deg:break
                if y:z[i+j]=F.add(z[i+j],F.mul(x,y))
    return z

def gpoly(F,h,cap=None):
    a=[1]
    for j in range(F.d):
        a=product_E(F,a,h,cap)
        h=[F.power(b,F.q)for b in h]
    assert all(0<=x<F.q for x in a)
    return a

def parameters(F,N,s,target):
    b=[0]*s
    for j,v in enumerate(target,1):
        H=hpoly(F,N,b)
        G=gpoly(F,H,j)
        # At j=1 choose a full degree h_1 (currently zero). At other
        # positions correct the trace by the required additive difference.
        b[j-1]=F.mul(F.preimage((v-G[j])%F.q,j==1),pow(-N,-1,F.q))
    assert gpoly(F,hpoly(F,N,b))[1:1+len(target)]==list(target)
    return b

def trim(a):
    while a and not a[-1]:a.pop()
    return a
def mod_q(q,a,b):
    z=trim(a[:])
    while len(z)>=len(b):
        w=pow(b[-1],-1,q)*z[-1]%q
        j=len(z)-len(b)
        for i,v in enumerate(b):z[i+j]=(z[i+j]-w*v)%q
        trim(z)
    return z
def verify(q,g):
    if q==2:
        verify_bin(int(''.join(map(str,g)),2))
        return
    m=len(g)-1
    P=g[::-1]
    checks={m//j for j in factors(m)}
    V=[0,1]
    for i in range(1,m+1):
        Z=[0]*(q*len(V))
        Z[::q]=V
        V=mod_q(q,Z,P)
        if i in checks:
            G=V+[0,0]
            G[1]=(G[1]-1)%q
            A=P;G=trim(G)
            while G:A,G=G,mod_q(q,A,G)
            assert len(A)==1
    assert V==[0,1]
def transform(q,g):
    # Descending lists. (1+T^2)^(D-j)*T^j.
    D=len(g)-1
    P=[0]*(2*D+1)
    for j,a in enumerate(g):
        if a:
            if q==2:
                u=i=D-j
                while True:
                    P[2*i+j]^=1
                    if not i:break
                    i=(i-1)&u
            else:
                for i in range(D-j+1):
                    P[2*i+j]=(P[2*i+j]+a*comb(D-j,i))%q
    assert P[0]==1 and P==P[::-1]
    return P
def criterion(q,g):
    if q==2:return bool(g[-2])
    assert q==3
    return sum(g)*sum((-1)**j*v for j,v in enumerate(g))%3==2 # D even

def toy(q,d,N):
    rows=[];F=E(q,d)
    for target in product(range(q),repeat=2):
        b=parameters(F,N,3,target)
        all_g=[]
        for t in range(F.Q):
            b[-1]=t
            g=gpoly(F,hpoly(F,N,b))
            assert g[1:3]==list(target)
            verify(q,g)
            good=criterion(q,g)
            if good:
                P=transform(q,g);verify(q,P)
            else:
                try:verify(q,transform(q,g))
                except AssertionError:pass
                else:raise AssertionError("Unexpected irreducible reciprocal")
            all_g.append([''.join(map(str,g)),good])
        rows.append(dict(prefix=''.join(map(str,target)),b=b[:2],members=all_g))
    return dict(q=q,d=d,N=N,rows=rows)

def full():
    E0=E(2,20)
    N=31;s=4;u=2
    assert N>max(2*(s-1),s*u*u) and E0.Q>(4*N*u*4)**2
    out=[]
    for target in product(range(2),repeat=2):
        b=parameters(E0,N,s,target)
        for t in range(E0.Q):
            b[-1]=t
            g=gpoly(E0,hpoly(E0,N,b))
            assert g[1:3]==list(target)
            if criterion(2,g):
                verify(2,g)
                F=transform(2,g)
                verify(2,F)
                out.append(dict(leading=list(target),parameters=b[:],g=''.join(map(str,g)),
                                reciprocal=''.join(map(str,F))))
                break
        else:raise AssertionError("No SRIM")
    return out

def run():
    return dict(binary=toy(2,3,7),ternary=toy(3,2,8),bound=full())

if __name__=='__main__':
    R=run()
    path=Path(__file__).resolve().parent/'expected'/'prescribed.json'
    assert R==json.loads(path.read_text(encoding='utf-8'))
    print('PASS. Reciprocal successes:',
        [[sum(w[1]for w in a['members']) for a in R[k]['rows']]for k in ('binary','ternary')],
        'sufficient-bound degrees:',[(len(a['g'])-1,len(a['reciprocal'])-1)for a in R['bound']])
