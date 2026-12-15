"""Uniform and reduced cutoffs for positive integer roots of Moser polynomials.
Stand-alone Python 3.10+, no numerical logarithms and no third party imports.
The local calculation uses only integer residue classes, including at the last digit.
"""
import sys,csv,math,time
from pathlib import Path
from argparse import ArgumentParser

def factors(s):
    p=2
    while p*p<=s:
        if s%p==0:
            e=0
            while s%p==0:
                s//=p
                e+=1
            yield p,e
        p+=1
    if s>1:yield s,1

def lg(x):
    assert x>=1
    return (x-1).bit_length()

def v(x,p):
    assert x
    e=0
    while x%p==0:
        x//=p
        e+=1
    return e

def digits(x,p):
    z=0
    while x:
        x//=p
        z+=1
    return z

def bound(s):
    assert s>=3
    primes=[p for p,e in factors(s)]
    d=len(primes)+2
    C=2*30**(d+3)*d**5*s*lg(s)**2*math.prod(lg(p) for p in primes)
    L=lg(2*s*s*C)
    return 4*s*s*C*L

def B(s,p,h,t):
    """t=k-1. Reciprocal denominators are units mod p^h."""
    m=p**h
    return sum(pow(j,t,m)*pow(s-j,-1,m) for j in range(1,s) if j%p)%m

def series(s,p,h):
    """One polynomial modulo p^h per t=r+(p-1)x. Exact at all x>=0."""
    m=p**h
    fac=math.factorial(h-1)
    more=p**v(fac,p)
    M=m*more
    # Pack the h sums in disjoint bit windows. Each is less than s*M*M.
    w=(s*M*M).bit_length()
    mask=(1<<w)-1
    accum=[0]*(p-1)
    for j in range(1,s):
        if j%p==0:continue
        a=pow(s-j,-1,M)
        y=(pow(j,p-1,M)-1)%M
        pack=0
        for i in range(h):
            pack+=a<<(w*i)
            a=a*y%M
        z=1
        for r in range(p-1):
            accum[r]+=pack*z
            z=(j*z)%M
    # Convert the truncated binomial basis to ordinary powers.
    rows=[]
    row=[1]
    for i in range(h):
        f=math.factorial(i)
        u=p**v(f,p)
        b=pow(f//u,-1,m)
        rows.append((u,[(x*b)%m for x in row]))
        row=[((row[k-1] if k else 0)-i*(row[k] if k<len(row) else 0))%m
             for k in range(len(row)+1)]
    for r,total in enumerate(accum):
        A=[0]*h
        for i,(u,c) in enumerate(rows):
            a=((total>>(w*i))&mask)%M
            assert a%u==0
            a=a//u%m
            if a:
                for j,x in enumerate(c):
                    A[j]+=a*x
        yield r,[x%m for x in A]

def at(A,x,m):
    y=0
    for a in reversed(A):y=(y*x+a)%m
    return y

def shift(A,b,p,m):
    """Substitute b+pY into the integral polynomial mod m."""
    n=len(A)
    V=A[:]
    for j in range(n-2,-1,-1):
        for i in range(j,n-1):
            V[i]=(V[i]+b*V[i+1])%m
    y=1
    for i in range(n):
        V[i]=V[i]*y%m
        y=y*p%m
    while V and not V[-1]:V.pop()
    return V

class MorePrecision(Exception):
    pass

def solve(A,p,m,r,step,T,out,stats):
    # Return all t=r+step*x<=T, x>=0, with A(x)=0 mod m.
    if r>T:return
    stats[0]+=1
    if step>T-r:
        if not A or A[0]%m==0:out.append(r)
        return
    if not A:raise MorePrecision
    g=math.gcd(m,*A)
    if g==m:raise MorePrecision
    if g>1:
        A=[a//g for a in A]
        m//=g
    Q=[a%p for a in A]
    while Q and Q[-1]==0:Q.pop()
    assert Q
    if len(Q)==1:return
    if len(Q)==2:
        roots=[(-Q[0]*pow(Q[1],-1,p))%p]
    else:
        roots=[b for b in range(p) if at(Q,b,p)==0]
    stats[1]+=len(roots)
    for b in roots:
        solve(shift(A,b,p,m),p,m,r+step*b,step*p,T,out,stats)

def large(s,p,T):
    h=digits(T,p)+4
    while True:
        out=[]
        stats=[0,0]
        m=p**h
        try:
            for r,A in series(s,p,h):
                solve(A,p,m,r,p-1,T,out,stats)
        except MorePrecision:
            h+=max(3,h//2)
            continue
        if len(out)>2*p:
            h+=3
            continue
        for t in out:assert not B(s,p,h,t)
        return h,out,stats

def reduce(s):
    T=bound(s)
    hp={}
    extra=set()
    calls=arcs=0
    N=math.lcm(*range(1,s))
    stop=4*s
    for p,e in factors(s):
        if p==2:
            h=2*e-1
        elif p==3:
            h=2*e-1+digits(T+1,3)
        else:
            h,out,stats=large(s,p,T)
            extra.update(out)
            calls+=stats[0]
            arcs+=stats[1]
        hp[p]=h
        stop=max(stop,digits(s-1,p)-1+h)
        if p**e>2:
            stop=max(stop,2*(s.bit_length()+h*p.bit_length()))
        else:
            assert p==2 and h==1
        N*=p**(h-1)
    stop=max(stop,(s-1)*N.bit_length())
    assert T>stop
    return (s,T,' '.join(f'{p}^{h}' for p,h in hp.items()),calls,arcs,N.bit_length(),stop,
            ' '.join(str(t+1)for t in sorted(extra)if t>=stop))

fields=['s','uniform_bound_t','local_precisions','nodes','children','bits_N','max_k_before_extras','extra_k']
dest=Path('results/moser_cutoffs.csv')

def audit():
    # Small direct checks for every output coefficient, or against exhaustive scans.
    import random
    rng=random.Random(622421)
    for s in range(3,161):
        for p,e in factors(s):
            if p in [2,3]:
                for t in [*range(21),74,80,3**6-1,3**7-1,2**8-1]:
                    u=(e-1 if t%2 else 2*e-2) if p==2 else (e-1 if t%2 else 2*e-1+v(t+1,p))
                    assert v(B(s,p,u+1,t),p)==u,(s,p,t,u)
            elif s<46 or p<20:
                for h in (2,5,16):
                    m=p**h
                    out=[]
                    for r,A in series(s,p,h):
                        for x in (0,1,2,19,47,rng.randrange(1<<80)):
                            assert at(A,x,m)==B(s,p,h,r+(p-1)*x)
                        b=rng.randrange(p)
                        U=shift(A,b,p,m)
                        for x in (0,1,6,8191):
                            assert at(U,x,m)==at(A,b+p*x,m)
                    if h==16:
                        for r,A in series(s,p,h):solve(A,p,m,r,p-1,220,out,[0,0])
                        assert sorted(out)==[t for t in range(221)if B(s,p,h,t)==0]
    print('PASS arithmetic of prime powers, exact series and residue recursion',flush=True)

def main():
    args=ArgumentParser()
    args.add_argument('--first',type=int,default=4)
    args.add_argument('--last',type=int,default=1024)
    args.add_argument('--write',action='store_true')
    args.add_argument('--audit',action='store_true')
    args.add_argument('--demo',action='store_true')
    opt=args.parse_args()
    if opt.audit:audit()
    if opt.demo:
        for s in (3,4,5,6,24,77,133,200,201,232,286,486,509,512,1000,1024):
            t0=time.perf_counter()
            print(reduce(s),round(time.perf_counter()-t0,3),flush=True)
        return
    assert 4<=opt.first<=opt.last<=1024
    expected={}
    if opt.write:
        assert opt.first==4 and opt.last==1024
    else:
        with dest.open('r',encoding='ascii',newline='') as f:
            records=list(csv.reader(f))
        assert records[0]==fields
        assert [int(r[0]) for r in records[1:]]==list(range(4,1025))
        expected={int(r[0]):r for r in records[1:]}
    data=[]
    for s in range(opt.first,opt.last+1):
        row=list(map(str,reduce(s)))
        if not opt.write:assert row==expected[s],s
        data.append(row)
        if s%25==0 or row[-1] or s==opt.last:print('checked',s,'K',row[-2],'extra',row[-1],flush=True)
    if opt.write:
        with dest.open('w',encoding='ascii',newline='') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(fields)
            writer.writerows(data)
    print('WROTE' if opt.write else 'MATCH',len(data),'orders')
if __name__=='__main__':main()
