"""A primitive element on every line A_a, for odd p and n >= 5.
Reproduce with python -B checks/artin_lines.py. Integer arithmetic only.
"""
from array import array
from pathlib import Path
from math import gcd,isqrt,prod
import json,sys
if not __debug__:raise RuntimeError("Assertions must be enabled.")

def prime(z):
    return z>=2 and all(z%k for k in range(2,isqrt(z)+1))
P=[z for z in range(2,16500) if prime(z)]
def lower_primes(n,limit=1):
    v=[]
    for p in P:
        if p>limit:break
        if n%p==0:v.append(p)
        while n%p==0:n//=p
    for p in P:
        if p<=limit:continue
        if n<p:return v
        v.append(p);n//=p
    raise ValueError('more primes needed')


def sieve(p,n,v,tail=0,test=None):
    # Optional tail of at most floor(np/2) primes, the i-th at least 2pi+1.
    H=10**9
    d=H
    if tail:
        d-=((1+(tail-1).bit_length())*H+2*p-1)//(2*p)
    if d<=0:return None
    for k in range(len(v),-1,-1):
        rem=len(v)+tail-k
        a=2**k*(2*d+(rem-1)*H)-d
        if test is None:
            ok=p**n*d*d>(p-1)**2*a*a
        else:
            ok=test*d*d>a*a
        if ok:return k
        if k:
            d-=(H+v[k-1]-1)//v[k-1]
            if d<=0:break
    return None

def fine_tail(p,n,bound=2000000):
    # Every prime dividing this integer is 1 modulo 2p.
    z=(p**(p*n)-1)//(p**n-1)
    v=[]
    d=1+2*p
    while d<=bound and z>1:
        if z%d==0:
            v.append(d)
            while z%d==0:z//=d
        d+=2*p
    while z>=d:
        v.append(d);z//=d;d+=2*p
    return v

def mixed(p,n,b,A):
    # Separate costs for the failures at each remaining prime.
    from fractions import Fraction as F
    Q=p**n
    t=F(isqrt(10**12*Q-1)+1,10**6)
    E=(p-1)*t
    D=(p-2)*t+1
    best=None
    for k in range(len(b)+1):
        c=prod(1-F(1,r) for r in b[:k])
        w=2**k
        left=c*(Q-(w-1)*E)
        mid=[]
        for group,R in [(b[k:],E),(A,D)]:
            for r in group:
                mid_cost=c*(F(Q,r)+E*(w-F(1,r)))
                direct=F(Q,r)+R*(1-F(1,r))
                if mid_cost<=direct:mid.append(r)
                left-=min(mid_cost,direct)
        v=(left,k,mid)
        if best is None or v>best:best=v
    return best

def finite():
    groups={}
    stages={}
    for t in range(14,48):
        z=2**t
        s=sieve(z,5,lower_primes(2**(5*t+5)),5*z,z**3)
        assert s is not None
        stages[t]=s
    residual=[]
    for n in range(5,48):
        counts=[0]*5
        for p in P:
            if p==2:continue
            if p>=17 and (n>=10 or p>=2**14):break
            M=p**n-1
            if sieve(p,n,lower_primes(M),n*p//2)is not None:
                counts[0]+=1;continue
            b=lower_primes(M,3000)
            if sieve(p,n,b,n*p//2)is not None:
                counts[1]+=1;continue
            assert p<=211
            if sieve(p,n,lower_primes(p**(p*n)-1,3000)) is not None:
                counts[2]+=1;continue
            A=DIV[p] if n==6 else fine_tail(p,n)
            assert n==5 or n==6
            gap,k,mid=mixed(p,n,b,A)
            if gap>0:counts[3]+=1
            else:
                assert n==6 and p==5
                counts[4]+=1
            residual.append(dict(p=p,n=n,base=b,tail=A,k=k,mid=mid,
                                 floor=gap.numerator//gap.denominator))
        groups[str(n)]=counts
    return groups,list(stages.values()),residual

# Complete prime divisors of L=(Q^p-1)/(Q-1) at n=6.
DIV={3:[19,37,757],5:[11,61,71,181,521,1741,7621],
     11:[23,67,89,199,661,1453,9439,15797,58367,991651,1806113,
         1169382127,637265428480297]}
# The residue of a primitive root modulo r, and distinct primes in r-1.
LUCAS={1169382127:(3,[2,3,11,17717911]),
       17717911:(3,[2,3,5,7,17,709]),
       637265428480297:(5,[2,3,7,11,31,1235987813]),
       1235987813:(2,[2,37,1889,4421])}
def verify_factors(n,v):
    assert sorted(set(v))==v
    for r in v:
        assert n%r==0
        if r in LUCAS:
            a,w=LUCAS[r];verify_factors(r-1,w)
            assert pow(a,r-1,r)==1 and all(pow(a,(r-1)//l,r)!=1 for l in w)
        else:assert prime(r)
        while n%r==0:n//=r
    assert n==1

# The ground field is F_p[Y]/(Y^6+B(Y)) with B of degree at most two.
BETA={3:5,5:7,11:151}
class Ground:
    def __init__(self,p,B):
        self.p=p;self.q=q=p**6;self.h=h=q-1
        assert 0<B<p**3
        # Multiply an encoded element x by Y. Only the three lowest digits
        # of (x*p) mod q need correction for the leading coefficient.
        table=[]
        for c in range(p):
            table.append([sum(((w//p**i-c*(B//p**i))%p)*p**i for i in range(3))
                          for w in range(p**3)])
        index=array('i',[-1])*q;values=array('i',[0])*h
        x=1
        m=p**3
        for i in range(h):
            assert x!=0 and index[x]<0
            index[x]=i;values[i]=x
            hi,w=divmod(x*p,q)
            v,s=divmod(w,m)
            x=v*m+table[hi][s]
        assert x==1
        self.index=index;self.values=values
        self.zech=array('i',(index[x+1 if x%p!=p-1 else x-p+1] for x in values))
    # Store nonzero elements by exponent and zero as -1.
    def add(self,i,j):
        if i<0:return j
        if j<0:return i
        k=self.zech[(j-i)%self.h]
        return -1 if k<0 else (i+k)%self.h
    def trace_one(self,e):
        s=-1;t=e
        for j in range(6):
            s=self.add(s,t)
            t=t*self.p%self.h
        return s==0
    def eligible(self,e,fac):
        # Work modulo X^p-X-Y^e. The represented field was proved above.
        p=self.p;h=self.h;add=self.add
        M=self.q**p-1
        one=[0]+[-1]*(p-1);X=[-1,0]+[-1]*(p-2)
        def mul(a,b):
            w=[-1]*(2*p-1)
            for j,x in enumerate(a):
                if x<0:continue
                for k,y in enumerate(b):
                    if y>=0:w[j+k]=add(w[j+k],(x+y)%h)
            for j in range(2*p-2,p-1,-1):
                if w[j]<0:continue
                w[j-p+1]=add(w[j-p+1],w[j])
                w[j-p]=add(w[j-p],(w[j]+e)%h)
            return w[:p]
        squares=[X]
        for j in range(1,M.bit_length()):squares.append(mul(squares[-1],squares[-1]))
        def power(N):
            s=one
            while N:
                s=mul(s,squares[(N&-N).bit_length()-1]);N&=N-1
            return s
        assert power(self.q)==[0,0]+[-1]*(p-2)
        assert power(M//h)==[e]+[-1]*(p-1)
        assert power(M)==one
        return all(power(M//l)!=one for l in fac)

def candidates(p,K,fac):
    if p==3:return [5,11,15,16,34,38]
    if p==5:return [24,37,72,74,118,124,133,143,179,201]
    # The nine rows for each parity. Fix the labels at 3,5,7,
    # and take admissible exponents with no repetition at 19 or 37.
    assert p==11
    result=[]
    for bit in (0,1):
        done=[]
        for a,b,c in [(0,0,0),(0,1,1),(0,2,2),(1,0,1),(1,3,0),
                      (1,4,3),(2,0,4),(2,1,5),(2,3,6)]:
            start=next(i for i in range(bit,210,2) if (i%3,i%5,i%7)==(a,b,c))
            for e in range(start,K.h,210):
                if any(e%19==x%19 or e%37==x%37 for x in done):continue
                if K.trace_one(e) and K.eligible(e,fac):
                    done.append(e);break
            else:raise ValueError((a,b,c,bit))
        result.extend(done)
    return result

def lines(p):
    K=Ground(p,BETA[p])
    h=K.h;fac=DIV[p]
    verify_factors((K.q**p-1)//h,fac)
    # Test every scale by its exponent i. The large-prime tests are
    # unchanged by ground-field scaling. Record the additional coverage of each row.
    missing=range(h);out=[]
    for e in candidates(p,K,fac):
        assert K.trace_one(e) and K.eligible(e,fac)
        left=[i for i in missing if gcd(e+p*i,h)!=1]
        if len(left)<len(missing):
            out.append([e,len(missing)-len(left)])
        if not left:
            assert len(out)=={3:6,5:10,11:18}[p]
            return out
        missing=left
    raise ValueError(('gap',p,len(missing)))

def run():
    for n,p in [(5,2**48),(6,2**14),(10,17)]:
        assert p**(21*n-96)>(4*n)**48*2**(168+4*n)
    assert 3**19>32*48*2**16
    S,T,R=finite()
    assert list(map(sum,zip(*S.values())))==[9234,378,53,19,1]
    out={'sieve':S,'dyadic_cores':T,'mixed':R}
    for p in (3,5,11):
        data=lines(p)
        assert sum(n for _,n in data)==p**6-1
        print(p,data,flush=True)
        out[str(p)]=dict(B=BETA[p],L_factors=DIV[p],exponent_and_new_scales=data)
    return out
if __name__=='__main__':
    data=run()
    path=Path(__file__).resolve().parent/'expected'/'artin_lines.json'
    assert data==json.loads(path.read_text(encoding='utf-8'))
    print('PASS. Every nonzero scale at p=3,5,11 and n=6, and all sieve comparisons.')
