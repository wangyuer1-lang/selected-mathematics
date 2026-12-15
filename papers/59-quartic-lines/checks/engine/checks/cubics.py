"""Cubic primitive polynomials X^3+X^2+X+lambda.
Recompute the analytic cutoff, sieve the small fields and verify all
remaining witnesses. Integer arithmetic only, with no external library.
Run python -B checks/cubics.py from the distribution root.
"""
from math import prod, isqrt
from pathlib import Path
from functools import lru_cache
from collections import Counter
import json,sys
if not __debug__:raise RuntimeError("Run with assertions enabled.")
CAP=4200000
SCALE=10**6

def primes(n):
    marks=bytearray([1])*(n+1)
    marks[0]=marks[1]=0
    for p in range(2,isqrt(n)+1):
        if marks[p]:
            marks[p*p:n+1:p]=bytes((n-p*p)//p+1)
    return [k for k,x in enumerate(marks)if x]

P=primes(500)
@lru_cache(maxsize=None)
def threshold(v):
    # v bounds the true list of prime divisors from below, with
    # possible extra entries appended. Minimize over core sizes.
    s=len(v); best=(2**s-1,1,s)
    d=SCALE
    for k in range(s-1,-1,-1):
        d-=(SCALE+v[k]-1)//v[k]
        if d<=0:break
        num=(2**k)*(2*d+(s-k-1)*SCALE)-d
        if num*best[1]<best[0]*d:best=num,d,k
    return best

def cutoff():
    # Q>(7*num/den+2)^2 implies Q-2>7*sqrt(Q)*num/den.
    rows=[]
    for s in range(1,65):
        a,b,k=threshold(tuple(P[:s]))
        limit=((7*a+2*b)**2)//b**2
        low=prod(P[:s])
        if s<=16:assert limit<=CAP
        else:assert limit**3<=low
        rows.append([s,k,limit])
    assert (7*(2**64)+2)**6<prod(P[:64]) and P[64]>64
    return rows

def fields():
    for p in primes(CAP):
        if p==3:continue
        Q=p;d=1
        while Q<=CAP:
            if (p==2 and d%2==0)or (p!=2 and Q%4==1):
                yield Q,p,d
            Q*=p;d+=1

def minorant(M):
    # Trial division through 97. A residual represented by s primes
    # at least 101 is at least the product of the first s such primes.
    v=[]
    for p in P:
        if p>97:break
        if M%p==0:
            v.append(p)
            while M%p==0:M//=p
    for p in P:
        if p<=97:continue
        if M<p:return tuple(v)
        v.append(p)
        M//=p
    raise ArithmeticError('Prime list too short')

def factors(M):
    f=[]
    for p in primes(isqrt(M)):
        if p*p>M:break
        if M%p==0:
            f.append(p)
            while M%p==0:M//=p
    if M>1:f.append(M)
    return tuple(f)

def passes(Q,p,v):
    a,b,_=threshold(v)
    N,C=(Q-1,2) if p==2 else (Q-2,7)
    return (N*b)**2>Q*(C*a)**2

def sift():
    cutoff()
    counts=Counter()
    exceptions=[]
    for Q,p,d in fields():
        counts['fields']+=1
        if passes(Q,p,minorant(Q**3-1)):
            counts['minorant']+=1
            continue
        v=tuple(sorted(set(factors(Q-1)+factors(Q*Q+Q+1))))
        if passes(Q,p,v):
            counts['exact']+=1
            continue
        counts['witness']+=1
        exceptions.append((Q,p,d,v))
    return counts,sorted(exceptions)

def digits(b,p,d):
    a=[]
    for _ in range(d):
        b,x=divmod(b,p)
        a.append(x)
    assert b==0
    return a
def pack(a,p):
    s=0
    for x in reversed(a):s=s*p+(x%p)
    return s

def arithmetic(p,d,B):
    if d==1:
        assert B==0
        return (lambda a,b:(a+b)%p,lambda a:(-a)%p,lambda a,b:a*b%p)
    f=digits(B,p,d)
    if d==2:
        def add(a,b):return (a+b)%p+p*((a//p+b//p)%p)
        def neg(a):return (-a)%p+p*((-(a//p))%p)
        def mul(a,b):
            x,y=divmod(a,p)
            z,w=divmod(b,p)
            t=x*z
            return (y*w-f[0]*t)%p+p*((y*z+x*w-f[1]*t)%p)
        return add,neg,mul
    def add(a,b):
        return pack([x+y for x,y in zip(digits(a,p,d),digits(b,p,d))],p)
    def neg(a):
        return pack([-x for x in digits(a,p,d)],p)
    def mul(a,b):
        u,v=digits(a,p,d),digits(b,p,d)
        z=[0]*(2*d-1)
        for i,x in enumerate(u):
            for j,y in enumerate(v):z[i+j]+=x*y
        for i in range(2*d-2,d-1,-1):
            t=z[i]%p
            for j,x in enumerate(f):z[i-d+j]-=t*x
        return pack(z[:d],p)
    return add,neg,mul

def cubic(A,w):
    # X^3= -w - X - X^2 and X^4 = w + (1-w) X.
    add,neg,mul=A
    v=add(1,neg(w))
    def times(l,r):
        a,b,c=l;x,y,z=r
        u=add(mul(b,z),mul(c,y));t=mul(c,z)
        return (add(mul(a,x),mul(w,add(t,neg(u)))),
                add(add(mul(a,y),mul(b,x)),add(mul(t,v),neg(u))),
                add(add(mul(a,z),mul(c,x)),add(mul(b,y),neg(u))))
    return times

def power(x,n,times,one):
    y=one
    while n:
        if n&1:y=times(y,x)
        n>>=1
        if n:x=times(x,x)
    return y

def full_order(x,n,v,times,one):
    # The input lists every distinct prime divisor of n.
    return (power(x,n,times,one)==one and
            all(power(x,n//r,times,one)!=one for r in v))

def find(Q,p,d,v):
    small=[r for r in v if (Q-1)%r==0]
    for B in ([0] if d==1 else range(1,Q)):
        A=arithmetic(p,d,B)
        if d==1 or full_order(p,Q-1,small,A[2],1):break
    else:raise ValueError(Q)
    for w in range(1,Q):
        if not full_order(w,Q-1,small,A[2],1):continue
        if full_order((0,1,0),Q**3-1,v,cubic(A,w),(1,0,0)):
            return [Q,p,d,B,w,list(v)]
    raise ValueError(('No witness',Q))

def small_rows():
    out=[]
    for Q,p,d,B in [(4,2,2,3),(5,5,1,0),(13,13,1,0),(16,2,4,3),(17,17,1,0),(25,5,2,7)]:
        A=arithmetic(p,d,B)
        M=Q**3-1
        v=factors(M)
        data=[]
        for w in range(1,Q):
            R=cubic(A,w);X=(0,1,0);one=(1,0,0)
            if power(X,M,R,one)!=one:
                data.append(0);continue
            e=M
            for r in v:
                while e%r==0 and power(X,e//r,R,one)==one:e//=r
            data.append(e)
        out.append([Q,p,d,B,list(v),data])
    return out

def run():
    counts,rest=sift()
    rows=[find(*r)for r in rest]
    assert len(rows)==938 and rows[-1][0]==326041
    return dict(cap=CAP,cutoffs=cutoff(),counts=dict(counts),
                columns=['Q','p','d','B','lambda','prime divisors of M'],
                witnesses=rows,examples=small_rows())

if __name__=='__main__':
    doc=run()
    path=Path(__file__).resolve().parents[1]/'results'/'cubics.json'
    if '--write' in sys.argv:
        # Keep a certificate on a single line.
        head={k:v for k,v in doc.items()if k!='witnesses'}
        s=json.dumps(head,indent=2)[:-2]+',\n  "witnesses": [\n    '
        s+=',\n    '.join(json.dumps(w)for w in doc['witnesses'])+'\n  ]\n}\n'
        path.write_text(s,encoding='utf-8')
    else:
        assert doc==json.loads(path.read_text(encoding='utf-8'))
    print('PASS.',doc['counts'],'largest witness',doc['witnesses'][-1])
