"""Independent integer and rational checks of the quartic sieve and census.
Uses only Python's standard library. The quartic fields for the orbit
representatives use a single primitive relation over the ground field.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter, defaultdict
from math import prod,isqrt,gcd
from itertools import combinations
import csv
if not __debug__:raise RuntimeError("Enable assertions")
DIR=Path(__file__).resolve().parents[1]/'results'
def rows(name):
    with open(DIR/('quartic_'+name+'.csv'),encoding='utf8',newline='') as fp:
        return list(csv.reader(fp))[1:]
def primality(limit):
    marks=bytearray([1])*(limit+1)
    for i in range(2,isqrt(limit)+1):
        if marks[i]:marks[2*i::i]=bytes(limit//i-1)
    return [i for i in range(2,limit+1) if marks[i]]
P=primality(1210001)
def primesof(n):
    v=[]
    for l in P:
        if l*l>n:break
        if n%l==0:
            v.append(l)
            while n%l==0:n//=l
    if n>1:v.append(n)
    return v
@lru_cache(None)
def criterion(v):
    best=F(2**len(v)-1)
    total=sum(F(1,x)for x in v)
    for i,ell in enumerate(v):
        if total<1:
            best=min(best,2**i*(2+(len(v)-i-1)/(1-total))-1)
        total-=F(1,ell)
    return 9*best**2
def lower_primes(m):
    out=[]
    for ell in P:
        if ell>97:break
        if m%ell==0:
            out.append(ell)
            while m%ell==0:m//=ell
    while m>=101:
        out.append(101)
        m//=101
    return tuple(out)

def exact_check(q,v):
    # Verify a successful inequality with separate rational arithmetic
    # and a finer (one part in a billion) upward root convention.
    E=F(isqrt(q*10**18)+1,10**9)*3
    if isqrt(q)**2==q:E=F(isqrt(q)*3)
    D=F(2,3)*E+1
    A=[l for l in v if (q-1)%l or l==2]
    B=[l for l in v if l not in A]
    def cap(l):
        if (q-1)%l==0 and l>2:return 4*(q-1)//l
        if (q+1)%l==0:return 2*(q+1)//l
        return isqrt((2*q*q+2)//l)
    @lru_cache(None)
    def parts(H):
        t=prod((F(l-1,l) for l in H),start=F(1))
        even=2**sum(l in A for l in H)
        allcount=2**len(H)
        error=(even-1)*D+(allcount-even)*E
        return t,error,allcount
    for i in range(min(4,len(A))+1):
        for j in range(min(4-i,len(B))+1):
            core=A[:i]+B[:j]
            den,loss,_=parts(tuple(sorted(core)))
            if loss>=q:continue
            score=den*(q-loss)
            subs=[parts(s)for n in range(len(core)+1)for s in combinations(sorted(core),n)]
            for l in v:
                if l in core:continue
                cost=F(cap(l))
                for t,u,h in subs:
                    mixed=u+D if l in A else h*E
                    cost=min(cost,t*((q-u)+(l-1)*mixed)/l)
                score-=cost
                if score<=0:break
            if score>0:return True
    return False

def sieve(inputs):
    for k in range(1,156):
        b=criterion(tuple(P[:k]))
        y=b.numerator//b.denominator
        assert y<=1210000 or y**4<=prod(P[:k])
    assert (3*2**156)**8<prod(P[:156]) and P[156]>256
    stats=Counter();seen=set()
    for p in P:
        q=p
        while q<=1210000:
            seen.add(q)
            if q in inputs:
                row=inputs[q]
                assert int(row[1])==p and q==p**int(row[2])
                assert [list(map(int,u.split())) for u in row[8:]]==[primesof(x)for x in (q-1,q+1,q*q+1)]
                stats['seeds']+=1
            elif criterion(lower_primes(q**4-1))<q:
                stats['rough']+=1
            else:
                v=tuple(sorted(set(l for x in (q-1,q+1,q*q+1) for l in primesof(x))))
                if criterion(v)<q:stats['ordinary']+=1
                else:
                    assert exact_check(q,v),q
                    stats['separated']+=1
            q*=p
    assert set(inputs)<=seen and len(seen)==93869 and len(inputs)==621
    print('Prime powers verified:',dict(stats),flush=True)
    return seen

def vec(z,b,n):
    assert 0<=z<b**n
    return tuple((z//(b**i))%b for i in range(n))
def pack(a,b):
    return sum(x*b**i for i,x in enumerate(a))
def factors_power(u,m,ms,one):
    y=one
    for x in bin(m)[2:]:
        y=ms(y,y)
        if x=='1':y=ms(y,u)
    return y
def small_field(row):
    q,p,d,f=map(int,row[:4])
    rel=vec(f,p,d)
    def product(x,y):
        a=vec(x,p,d);b=vec(y,p,d)
        c=[0]*(2*d-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):c[i+j]+=u*v
        for j in range(len(c)-1,d-1,-1):
            for i,v in enumerate(rel):c[j-d+i]-=c[j]*v
        return pack([x%p for x in c[:d]],p)
    if d==1:
        mul=[[x*y%p for x in range(q)] for y in range(q)]
        add=[[ (x+y)%p for x in range(q)] for y in range(q)]
    else:
        mul=[[product(i,j)for j in range(q)]for i in range(q)]
        add=[[pack([(a+b)%p for a,b in zip(vec(i,p,d),vec(j,p,d))],p)
              for j in range(q)]for i in range(q)]
    assert all(len(set(mul[j]))==q for j in range(1,q))
    return add,mul

class Direct:
    def __init__(self,row,T4):
        self.q=q=int(row[0]);self.p=int(row[1])
        self.add,self.mul=A,M=small_field(row)
        self.one=(1,0,0,0);self.T=(0,1,0,0)
        # Columns of multiplication by T^4,T^5,T^6, derived once.
        r=vec(T4,q,4)
        self.rel=[r]
        for _ in range(2):
            h=self.rel[-1]
            self.rel.append(tuple(A[c][M[h[3]][v]]for c,v in zip((0,)+h[:3],r)))
        self.m=q**4-1
        self.period=self.m//(q-1)
        self.pr=primesof(self.m)
        self.rad=prod(self.pr)
        self.a=gcd(self.period,self.rad)
        assert self.pwr(self.T,self.m)==self.one
        for l in self.pr:assert self.pwr(self.T,self.m//l)!=self.one
        self.log={}
        r=self.pwr(self.T,self.period);assert r[1:]==(0,0,0)
        y=1
        for i in range(q-1):
            self.log[y]=i*self.period;y=M[y][r[0]]
        assert len(self.log)==q-1 and y==1
    def times(self,x,y):
        s=[0]*7
        A=self.add;M=self.mul
        for i,u in enumerate(x):
            if u:
                r=M[u]
                for j,v in enumerate(y):s[i+j]=A[s[i+j]][r[v]]
        for i,z in enumerate(s[4:]):
            if z:
                r=M[z];t=self.rel[i]
                for j in range(4):s[j]=A[s[j]][r[t[j]]]
        return tuple(s[:4])
    def pwr(self,x,m):return factors_power(x,m,self.times,self.one)
    def verify(self,h,b):
        assert b!=(0,0,0,0)
        assert self.pwr(h,self.q**2)!=h or b[1:]!=(0,0,0)
        assert self.pwr(self.times(h,self.pwr(b,self.m-1)),self.q**2)!=self.times(h,self.pwr(b,self.m-1))
        tested=Counter()
        for t in range(self.q):
            w=tuple(self.add[c][self.mul[t][d]]for c,d in zip(h,b))
            for l in self.pr:
                if self.pwr(w,self.m//l)==self.one:
                    tested[l]+=1;break
            else:raise AssertionError(('primitive point',self.q,h,b,t))
        assert sum(tested.values())==self.q
        return dict(tested)
    def next_pair(self,x,e):
        y=self.pwr(vec(x,self.q,4),self.p)
        lead=next(r for r in reversed(y[1:])if r)
        inv=self.mul[lead].index(1)
        w=pack((0,)+tuple(self.mul[inv][i]for i in y[1:]),self.q)
        return w,(e*self.p+self.log[lead])%self.rad

def orbit_check(K,data,C):
    q=K.q
    r=K.rad
    assert C[:2]==[q,r]
    # Independent multiplicative-character lookup by exact exponentiation.
    dictionary={}
    for l in K.pr:
        w=K.pwr(K.T,K.m//l)
        z=K.one
        tags={}
        for i in range(l):
            tags[z]=(-i)%l
            z=K.times(z,w)
        assert len(tags)==l and z==K.one
        dictionary[l]=tags
    @lru_cache(None)
    def hits(x):
        t=vec(x,q,4)
        assert t[0]==0 and next(a for a in reversed(t)if a)==1
        assert K.pwr(t,q*q)!=t
        masks={l:[0]*l for l in K.pr}
        for i in range(q):
            row=(i,)+t[1:]
            for l,tags in dictionary.items():
                code=tags[K.pwr(row,K.m//l)]
                masks[l][code]|=1<<i
        return masks
    @lru_cache(None)
    def change(x):return K.next_pair(x,0)
    seen=set()
    goodT=set()
    casesT=0
    directions=set()
    directionsT=set()
    for Q,theta,z,length,tr in data:
        assert Q==q and 0<=z<r and 1<=length<=4*int(one_seed[q][2])
        cover=0
        for l,v in hits(theta).items():cover|=v[z%l]
        assert cover==2**q-1
        assert tr==int(z%K.a==0)
        casesT+=tr
        x,w=theta,z
        for i in range(length):
            assert (x,w)not in seen
            seen.add((x,w))
            assert (w%K.a==0)==bool(tr)
            directions.add(x)
            if tr:
                goodT.add((x,w))
                directionsT.add(x)
            y,h=change(x)
            x,w=y,(h+w*K.p)%r
        assert (x,w)==(theta,z)
    assert C[2:]==[len(directions),len(directionsT),len(seen),len(goodT),
        len(seen)*(K.m//r),len(goodT)*((q-1)//(r//K.a)),len(data),casesT],q
    hits.cache_clear();change.cache_clear()

def audit():
    wanted=sieve(one_seed)
    orb=defaultdict(list)
    for x in rows('orbits'):orb[int(x[0])].append(list(map(int,x)))
    totals={int(c[0]):list(map(int,c))for c in rows('census')}
    assert sorted(totals)==sorted(q for q in wanted if q<=73)
    assert set(orb)<=set(totals)
    direct=rows('affine')
    assert [int(x[0]) for x in direct]==sorted(q for q in wanted if q<200)
    parts=[0,0]
    nseen=0
    for r in direct:
        q,t4,n,L,T=map(int,r[:5])
        assert n==q*(q+1) and 0<=T<=L<=n
        nseen+=n
        a=Direct(one_seed[q],t4)
        for j,num in enumerate([L,T]):
            if not num:assert r[5+j]=='-';continue
            h,b=map(int,r[5+j].split())
            assert j==0 or b==1
            a.verify(vec(h,q,4),vec(b,q,4))
            parts[j]+=1
        if q<=73:
            assert [L,T]==totals[q][2:4]
            orbit_check(a,orb[q],totals[q])
            if L:print(q,len(orb[q]),'representatives, all nonprimitive',flush=True)
        else:assert not L
    assert nseen==661214 and parts==[21,13]
    sums=list(map(sum,zip(*totals.values())))[2:]
    assert sums==[2846,99,200017,161,3736514,508,49165,59]
    print('PASS. Independent rational sieve, primitive polynomial quotients, examples, orbit lengths and sums:',sums)
one_seed={int(r[0]):r for r in rows('seeds')}
if __name__=='__main__':audit()
