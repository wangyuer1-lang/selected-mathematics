"""Exact finite checks for Moser recovery via congruence classes and power sums.

This file uses the Python 3.10+ standard library. Full enumeration also uses
Java 17+ source-file mode for ResidueDeck.java, in a single thread.
No output files are written unless --write is given.
"""
from __future__ import annotations
import argparse
import json
import subprocess
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product, combinations
from math import gcd, comb, prod
from pathlib import Path


def compositions(n, m, prefix=()):
    if m == 1:
        yield prefix+(n,)
    else:
        for v in range(n+1):
            yield from compositions(n-v,m-1,prefix+(v,))


def center(c):
    return sum(i*x for i,x in enumerate(c)) % len(c)


def project(c, m):
    assert len(c) % m == 0
    return tuple(sum(c[i::m]) for i in range(m))


def perm(c, u):
    return tuple(c[j*u%len(c)] for j in range(len(c)))


def units(m):
    return [u for u in range(1,m) if gcd(u,m)==1]


def orbit(c):
    return min(perm(c,u) for u in units(len(c)))


def pair(c,d):
    return min(tuple(sorted((perm(c,u),perm(d,u)))) for u in units(len(c)))


def record(c,s):
    """The rows E_0,...,E_s. Each occurrence is used at most once."""
    m=len(c)
    a=[[0]*m for _ in range(s+1)]
    a[0][0]=1
    for r,t in enumerate(c):
        for _ in range(t):
            for j in range(s,0,-1):
                u,v=a[j],a[j-1]
                for i,x in enumerate(v):
                    u[(i+r)%m]+=x
    return a


def moser(n,s,k):
    return sum((-1)**(j-1)*j**(k-1)*comb(n,s-j) for j in range(1,s+1))


def columns(E,k,T):
    """Column r = sum_j (-1)^(j-1) j^(k-1) shift_(jr) E_(s-j)."""
    s,m=len(E)-1,len(E[0])
    w=[0]+[(-1)**(j-1)*j**(k-1) for j in range(1,s+1)]
    return [[sum(w[j]*E[s-j][(b-j*r)%m] for j in range(1,s+1))
             for b in range(m)] for r in T]


def full(A,p=65537):
    """Column independence modulo p suffices over Q."""
    pivots={}
    for row in A:
        v=list(row)
        for i in range(len(v)):
            if not v[i]%p:
                continue
            if i not in pivots:
                z=pow(v[i],-1,p)
                pivots[i]=[x*z%p for x in v]
                break
            v=[(a-v[i]*b)%p for a,b in zip(v,pivots[i])]
        else:
            return False
    return True


def reduce_row(v):
    d=gcd(*v)
    return [t//d for t in v] if d>1 else list(v)


def kernel(rows,n,p=2):
    """A rational nullspace basis spanning the kernel over the localization at p.

    The pivot of each primitive row is a p-unit. Back substitution only
    multiplies the free coordinate by units, so reduction mod p is valid.
    """
    piv=[]
    for row in rows:
        v=reduce_row(row)
        assert len(v)==n
        for j,b in piv:
            if v[j]:
                v=reduce_row([b[j]*x-v[j]*y for x,y in zip(v,b)])
        if any(v):
            j=next(i for i,x in enumerate(v) if x%p)
            piv.append((j,v))
    used={i for i,_ in piv}
    ans=[]
    for i in range(n):
        if i in used:
            continue
        v=[int(l==i) for l in range(n)]
        for j,b in reversed(piv):
            h=-sum(x*y for x,y in zip(v,b))
            v=[x*b[j] for x in v]
            v[j]=h
            v=reduce_row(v)
        assert v[i]%p
        ans.append(v)
    return ans


def row_basis(rows,n,p=2):
    return kernel(kernel(rows,n,p),n,p)


def feasible(A,b,m,p):
    """Consistency of A*x=b modulo the p-power m by unit pivots."""
    if not A or m==1:
        return True
    pivot=next(((i,j) for i,r in enumerate(A) for j,v in enumerate(r) if v%p),None)
    if pivot is None:
        if any(t%p for t in b):
            return False
        return feasible([[v//p for v in r] for r in A],[v//p for v in b],m//p,p)
    i,j=pivot
    h=pow(A[i][j],-1,m)
    C=[]
    d=[]
    for l,r in enumerate(A):
        if l!=i:
            z=h*r[j]%m
            C.append([(x-z*y)%m for t,(x,y) in enumerate(zip(r,A[i])) if t!=j])
            d.append((b[l]-z*b[i])%m)
    return feasible(C,d,m,p)


def mixed(E,k,T,v,U):
    """Columns of k times the mixed log-expansion term at a fixed v."""
    m,s=len(E[0]),len(E)-1
    F=[[0]*m for _ in range(s)]
    for j in range(1,s):
        for i in range(1,s-j+1):
            for a,r in zip(v,T):
                if a:
                    w=(-1)**(i+j)*k*i**(k-1)*a
                    for l,x in enumerate(E[s-i-j]):
                        F[j][(l+i*r)%m]+=w*x
    return [[sum(F[j][(l-j*r)%m] for j in range(1,s)) for l in range(m)] for r in U]


def equations(c,E,k,p):
    m=len(c)
    U=[i for i,a in enumerate(c) if a>0]
    T=[i for i in U if c[i]>=k]
    K=kernel(zip(*columns(E,k,T)),len(T),p)
    # B lists null vectors in the coordinates U, padded by zeros off T.
    B=[[v[T.index(i)] if i in T else 0 for i in U] for v in K]
    if not B:
        return U,[],[]
    C=columns(E,k+1,U)
    left=kernel([C[j] for j,r in enumerate(U) if c[r]>k],m,p)
    if not left:
        return U,B,[]
    rows=[[] for _ in left]
    for v,w in zip(K,B):
        H=mixed(E,k,T,v,U)
        for j,i in enumerate(U):
            if c[i]==k:
                H[j]=[x+w[j]*y for x,y in zip(H[j],C[j])]
        for L,z in zip(left,rows):
            z.extend(sum(x*y for x,y in zip(h,L)) for h in H)
    return U,B,row_basis(rows,len(U)*len(B),p)


def local(c,E,k,p,power,split=None):
    """Necessary leading and next moment test, with optional dyadic children."""
    U,B,W=equations(c,E,k,p)
    if not B:
        return False
    if not W and split is None:
        return True
    n,d=len(U),len(B)
    extra=(p==2 and k==1)
    N=power*(2 if extra else 1)
    S=[r*c[r]*(2 if k==1 else 1) for r in U]
    for a in product(range(p),repeat=d):
        if not any(a):
            continue
        v=[sum(b*x for b,x in zip(a,r))%p for r in zip(*B)]
        if split is not None:
            assert p==2 and power==len(c)
            if any(t and i not in U for i,t in enumerate(split)):
                continue
            if any(split) and v!=[split[i] for i in U]:
                continue
        for h in ((1,) if extra and split is not None and any(split)
                  else (0,1) if extra else (0,)):
            R=[(t+h*power*z)%N for t,z in zip(S,v)]
            D=[[sum(x*y for x,y in zip(row[j*n:(j+1)*n],R))%N
                for j in range(d)] for row in W]
            b=[-sum(x*y for x,y in zip(r,a))%N for r in D]
            if any(x%p for x in b):
                continue
            if feasible(D,[x//p for x in b],N//p,p):
                return True
    return False


def leading(c,s,H,primes):
    E=record(c,s)
    ans=[]
    for k in range(1,H+1):
        T=[r for r,z in enumerate(c) if z>=k]
        if full(columns(E,k,T)):
            continue
        if all(local(c,E,k,p,a) for p,a in primes):
            ans.append(k)
    return ans


def distinct_moments(c,d,s,primes):
    """First moments of two different histograms must lift to a common list."""
    U=[i for i,x in enumerate(c) if x]
    V=[i for i,x in enumerate(d) if x]
    A=columns(record(c,s),1,U)+columns(record(d,s),1,V)
    v=[i*c[i] for i in U]+[-i*d[i] for i in V]
    for p,a in primes:
        for r in row_basis(zip(*A),len(v),p):
            if sum(x*y for x,y in zip(r,v))%a:
                return False
    return True

def code(c):
    return ''.join(chr(65+t) for t in c)


def read(s):
    return tuple(ord(t)-65 for t in s)


def dyadic_check(x,y):
    """When x and y project to the same parent, enforce the divided-difference parity."""
    m=len(x)//2
    c=project(x,m)
    if c!=project(y,m):
        return True
    E=record(c,6)
    for k in range(1,5):
        q=1<<(k-1)
        if any((b-a)%q for a,b in zip(x,y)):
            continue
        mask=[((x[i]-y[i])//q)%2 for i in range(m)]
        if local(c,E,k,2,m,mask):
            return True
    return False


def children(c):
    m=len(c)
    for v in product(*(range(a+1) for a in c)):
        d=tuple(a-b for a,b in zip(c,v))+v
        if not center(d):
            yield d


def direct_lifts(same,other):
    """A compact independent alternative to the Java doubling kernel."""
    equal=set()
    different=set()
    checked=0
    for c,d in [(z,z) for z in same]+list(other):
        L=defaultdict(list)
        for x in children(c):
            checked+=1
            E=record(x,6)
            key=tuple(E[6])
            if c==d:
                for y in L[key]:
                    different.add(pair(x,y))
                u=1+len(c)
                if x<=perm(x,u) and any(not full(columns(E,k,[i for i,t in enumerate(x) if t>=k]))
                                      for k in range(1,max(same[c])+1)):
                    equal.add(orbit(x))
            L[key].append(x)
        if c!=d:
            for y in children(d):
                checked+=1
                key=tuple(record(y,6)[6])
                for x in L.get(key,[]):
                    different.add(pair(x,y))
    return equal,different,checked


def fast_lifts(same,other,plain=False):
    todo=[str(max(K))+' '+code(c) for c,K in sorted(same.items())]
    todo+=['0 '+code(c)+' '+code(d) for c,d in sorted(other)]
    if not todo:
        return set(),set(),0
    text=java('double',todo,plain)
    same1=set()
    diff=set()
    stars=defaultdict(set)
    checked=0
    for r in text.splitlines():
        row=r.split()
        if row[0]=='S':
            x=read(row[1])
            assert sum(x)==27 and not center(x)
            same1.add(orbit(x))
        elif row[0]=='D':
            stars[row[1]].update(row[1:])
        elif row[0]=='N':
            checked=int(row[1])
        else:
            raise AssertionError(row)
    # All equal replies have the same integer hash. Keep every pair within
    # every bucket, including equal hashes arising from distinct replies.
    for vals in stars.values():
        for x,y in combinations(sorted(vals),2):
            a,b=read(x),read(y)
            if record(a,6)[6]==record(b,6)[6]:
                diff.add(pair(a,b))
    def count(c):
        n=prod(z+1 for z in c)
        assert n%2==0 and sum(c)==27
        return n//2
    assert checked==sum(count(c) for c in same)+sum(count(c)+count(d) for c,d in other)
    return same1,diff,checked


def stage(h,candidates,pairs,upper,count):
    earlier={orbit(c):max(K) for c,K in upper.items()}
    good={}
    for c in sorted(candidates):
        H=earlier[orbit(project(c,h//2))] if upper else 4
        ks=leading(c,6,H,[(2,h)])
        if ks:
            good[c]=ks
    bad={p for p in pairs if distinct_moments(*p,6,[(2,h)])}
    kept={p for p in bad if dyadic_check(*p)} if h>2 else bad
    print(f'm={h}   lifts {count}   same {len(candidates)} -> {len(good)}   '
          f'unequal {len(pairs)} -> {len(bad)} -> {len(kept)}',flush=True)
    trace=dict(modulus=h,checked=count,same_rank=len(candidates),same=len(good),
               different_raw=len(pairs),different_linear=len(bad),different=len(kept))
    trace['kept_orders']={code(c):good[c] for c in sorted(good)}
    trace['kept_pairs']=[[code(c),code(d)] for c,d in sorted(kept)]
    if h==32:
        trace['rank_cases']=[code(c) for c in sorted(candidates)]
        trace['reply_pairs']=[[code(c),code(d)] for c,d in sorted(pairs)]
    return good,kept,trace


def java(mode,todo,plain=False):
    source=Path(__file__).resolve().with_name('ResidueDeck.java')
    cmd=['java','-Xmx280m','-XX:ActiveProcessorCount=1',str(source),mode]
    if plain:
        cmd.append('plain')
    return subprocess.run(cmd,input='\n'.join(todo)+'\n',text=True,check=True,
                          capture_output=True).stdout


def check27(last=32,plain=False,dual=True):
    assert [k for k in range(1,28) if moser(27,6,k)==0]==[4]
    data=[]
    C=sorted(c for c in compositions(27,2) if not center(c) and c[1])
    D={pair(c,d) for c,d in combinations(C,2) if record(c,6)[6]==record(d,6)[6]}
    R={c for c in C if any(not full(columns(record(c,6),k,[i for i,t in enumerate(c) if t>=k]))
                           for k in range(1,5))}
    same,other,row=stage(2,R,D,{},len(C))
    data.append(row)
    for m in [4,8,16,32]:
        if m>last:
            break
        if m<=8:
            E,D,n=direct_lifts(same,other)
            if dual:
                assert (E,D,n)==fast_lifts(same,other,plain)
        else:
            E,D,n=fast_lifts(same,other,plain)
        same,other,row=stage(m,E,D,same,n)
        data.append(row)
    if last==32:
        assert not same and not other,(same,other)
    return same,other,data


def first_primes(p):
    """All centered histograms for ten-sums at p=3,5, with exact reply comparisons."""
    records=defaultdict(list)
    candidates={}
    for c in compositions(32,p):
        if center(c):
            continue
        records[tuple(record(c,10)[10])].append(c)
        if c!=orbit(c) or max(c)==32:
            continue
        K=leading(c,10,6,[(p,p)])
        if K:
            candidates[c]=K
    different=[(c,d) for group in records.values() for c,d in combinations(group,2)]
    if p==3:
        assert not different
        assert candidates=={c:[6] for c in compositions(32,3)
             if not center(c) and min(c)>=6 and orbit(c)==c}
    if p==5:
        assert candidates=={(6,6,7,7,6):[1]}
        assert all(any((x-y)%5 for x,y in zip(c,d)) for c,d in different)
    out=dict(modulus=p,centered=sum(map(len,records.values())),records=len(records),
             collisions=len(different),same_nonconstant_orbits=len(candidates))
    return candidates,out


def cross3(C):
    """If the two C7 histograms differ, bound the differences along each C3 row."""
    minima={}
    for a in range(7):
        ds=[x for x in range(-5,5) if (x-a)%7==0]
        possible=[]
        for tail in product(ds,repeat=6):
            h=-sum(tail)
            if -2<=h<=8 and (h-a)%7==0:
                assert h==a
                possible.append(sum(max(x,0) for x in (h,)+tail))
        if possible:
            minima[a]=min(possible)
    assert minima=={0:0,2:10,3:12,4:12,6:6}
    good=[]
    for c in sorted(C):
        K=kernel(zip(*columns(record(c,10),6,[0,1,2])),3,7)
        assert len(K)==1
        v=K[0]
        if sum(v)%7==0:
            continue
        u=tuple((-x*pow(sum(v),-1,7))%7 for x in v)
        if sum(u)==6 and all(x>=minima.get(t,100) for x,t in zip(c,u)):
            good.append((c,u))
    assert good==[((8,9,15),(6,0,0)),((12,7,13),(6,0,0))]
    return good


def count_fixed_rows(rows,cols):
    @lru_cache(None)
    def f(row,i):
        if min(row)<0:
            return 0
        if i==len(cols):
            return int(sum(row)==0)
        return sum(f(tuple(a-b for a,b in zip(row,d)),i+1)
                   for d in compositions(cols[i],len(row)))
    return f(rows,0)


def count21():
    """Independent Burnside count for the representatives and the displacement test."""
    counts=[]
    for u in units(21):
        left=set(range(7))
        D={(0,0,0,0):1}
        while left:
            j=min(left)
            l=0
            t=j
            while t in left:
                left.remove(t)
                t=(t*u)%7
                l+=1
            # Fixing u determines an entire cycle of columns from its first triple.
            E=Counter()
            for x in compositions(8 if j==0 else 4,3):
                y=x
                z=[0,0,0]
                for _ in range(l):
                    z=[a+b for a,b in zip(z,y)]
                    y=perm(y,u%3)
                if y==x:
                    E[tuple(z)+(int(j==0 and x[0]>=6),)]+=1
            N=Counter()
            for a,v in D.items():
                for b,w in E.items():
                    N[tuple(i+j for i,j in zip(a,b))]+=v*w
            D=N
        ok={a:v for a,v in D.items() if min(a[:3])>=6 and center(a[:3])==0}
        good=sum(ok.values())
        extra=sum(v for a,v in ok.items() if a[3]==1 and
                  orbit(a[:3]) in ((8,9,15),(12,7,13)))
        counts.append((good,extra))
    h=len(counts)
    assert all(sum(x)%h==0 for x in zip(*counts))
    return tuple(sum(x)//h for x in zip(*counts))


def ten_scan(m,plain=False):
    """Read every star of hash matches and retest all pairs in full."""
    text=java('ten'+str(m),[],plain)
    stats=None
    same=set()
    pairs=set()
    buckets=defaultdict(set)
    for line in text.splitlines():
        tag,x,*y=line.split()
        if tag=='N':
            stats=tuple(map(int,[x]+y))
            continue
        c=read(x)
        assert len(c)==m and sum(c)==32 and center(c)==0
        if tag=='S':
            same.add(orbit(c))
        else:
            assert tag=='D' and len(y)==1
            d=read(y[0])
            assert len(d)==m and sum(d)==32 and center(d)==0
            buckets[c].update((c,d))
    for z in buckets.values():
        for c,d in combinations(sorted(z),2):
            if record(c,10)[10]==record(d,10)[10]:
                pairs.add(pair(c,d))
    assert stats is not None
    return sorted(same),sorted(pairs),stats


def modular_rank(L,p):
    B={}
    for row in L:
        v=list(row)
        for j in range(len(v)):
            if v[j]%p:
                if j not in B:
                    B[j]=[x*pow(v[j],-1,p)%p for x in v]
                    break
                v=[(x-v[j]*y)%p for x,y in zip(v,B[j])]
    return len(B)


def final21(c):
    """Certificate at 7 and 49. S is the average first moment on each cell."""
    E=record(c,10)
    for k in (2,3):
        T=[r for r,x in enumerate(c) if x>=k]
        assert not kernel(zip(*columns(E,k,T)),len(T),7)
    U,B,W=equations(c,E,1,7)
    assert U==list(range(21)) and len(W)==12
    R=[i*t for i,t in enumerate(c)]
    def dot(r):
        return sum(a*b for a,b in zip(R,r))
    A=[[dot(w[j*21:(j+1)*21])%7 for j in range(len(B))] for w in W]
    assert modular_rank(A,7)==1
    result=dict(code=code(c),basis=B,conditions=len(W),restriction=A)
    if len(B)==1:
        assert not local(c,E,1,7,7)
        return result
    assert len(B)==2 and all(a==b for a,b in A)
    # Normalize b=(1,-1+7t). Write S=R+7T. The remaining system is
    # (W1-W2) T + t W2 R = -(W1-W2) R / 7  modulo seven.
    A0=[[a-b for a,b in zip(w[:21],w[21:])] for w in W]
    assert all(dot(r)%7==0 for r in A0)
    D=[[v%7 for v in r]+[a[1]] for r,a in zip(A0,A)]
    b=[(-dot(r)//7)%7 for r in A0]
    aug=[r+[v] for r,v in zip(D,b)]
    assert not feasible(D,b,7,7)
    r=modular_rank(D,7)
    assert modular_rank(aug,7)==r+1
    result.update(rank=r,augmented_rank=r+1,augmented=aug)
    return result


def fifteen(same,pairs,stats):
    assert stats==(count_fixed_rows((12,7,13),(6,6,7,7,6)),)==(198957,)
    assert not pairs and len(same)==1040
    # The leading order projects to the nonzero first moment at C5.
    x=[c for c in same if local(c,record(c,10),1,3,3)]
    y=[c for c in x if local(c,record(c,10),1,5,5)]
    assert not y
    return dict(modulus=15,centered=stats[0],collisions=len(pairs),rank_orbits=len(same),
                after_three=len(x),after_five=len(y))


def check32(plain=False):
    assert [k for k in range(1,33) if moser(32,10,k)==0]==[6]
    C,z3=first_primes(3)
    _,z5=first_primes(5)
    print('m=3,5  ',z3,z5,flush=True)
    cases=cross3(C)
    same,other,stats=ten_scan(7,plain)
    a,b=(8,)+(4,)*6,(2,)+(5,)*6
    assert stats==(comb(38,6)//7,65916)==(394383,65916)
    assert same==[a,(32,)+(0,)*6] and other==[(b,a)]
    assert leading(a,10,6,[(7,7)])==[3]
    z7=dict(modulus=7,centered=stats[0],orbits=stats[1],different=other,same=a,leading=3)
    print('m=7  ',z7,flush=True)
    z15=fifteen(*ten_scan(15,plain))
    print('m=15 ',z15,flush=True)
    same,other,stats=ten_scan(21,plain)
    assert stats==count21()==(10892071,100633)
    assert len(same)==3 and len(other)==1
    c,d=other[0]
    assert orbit(project(c,3))==orbit(project(d,3))==(12,7,13)
    assert {project(c,7),project(d,7)}=={a,b}
    checks=[final21(v) for v in same]
    z21=dict(modulus=21,orbits=stats[0],cross_checks=stats[1],different=other,
             margins=cases,tests=checks)
    print('m=21 ',stats,'different',len(other),'same',len(same),'survivors 0',flush=True)
    return [z3,z5,z7,z15,z21]


def example8():
    xs=(1,2,4,8)
    a,b=[],[]
    for k in range(5):
        (a,b)[k%2].extend(sum(x) for x in combinations(xs,k))
    assert sorted(a)!=sorted(b) and sum(a)==sum(b)
    for s in (2,6):
        assert Counter(map(sum,combinations(a,s)))==Counter(map(sum,combinations(b,s)))
    assert moser(8,6,4)==moser(27,6,4)==0
    for n in range(4,31):
        assert 120*moser(n,6,4)==prod(n-i for i in (4,5,6,8,27))
    return [sorted(a),sorted(b)]


def quick27(result):
    assert result['eight']==example8()
    assert [k for k in range(1,28) if not moser(27,6,k)]==[4]
    last=result['stages'][-1]
    assert last['modulus']==32
    ranks=result['stages'][-2]['kept_orders']
    assert ranks and last['kept_orders']=={} and not last['kept_pairs']
    for name in last['rank_cases']:
        c=read(name)
        assert sum(c)==27 and len(c)==32 and not center(c)
        H=max(ranks[code(orbit(project(c,16)))])
        assert not leading(c,6,H,[(2,32)])
    assert len(last['rank_cases'])==last['same_rank']==6
    assert len(last['reply_pairs'])==last['different_raw']==17
    for x,y in last['reply_pairs']:
        c,d=read(x),read(y)
        assert c!=d and sum(c)==sum(d)==27 and len(c)==len(d)==32
        assert record(c,6)[6]==record(d,6)[6]
        assert not distinct_moments(c,d,6,[(2,32)]) or not dyadic_check(c,d)
    print('27  terminal cases match. Completeness requires the full run.')


def quick32(result):
    assert [k for k in range(1,33) if not moser(32,10,k)]==[6]
    z=result['stages'][-1]
    assert z['modulus']==21 and len(z['tests'])==3
    assert tuple([z['orbits'],z['cross_checks']])==count21()
    for entry in z['tests']:
        assert entry==final21(read(entry['code']))
    c,d=z['different'][0]
    assert record(c,10)[10]==record(d,10)[10] and orbit(project(c,3))==(12,7,13)
    print('32  terminal cases match. Completeness requires the full run.')


def main():
    if not __debug__:
        raise SystemExit('This checker needs Python assertions. Do not use -O.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',choices=('27','32','both'),default='both')
    p.add_argument('--plain',action='store_true',
                   help='direct dyadic columns or integer Newton recursion for ten-sums')
    p.add_argument('--quick',action='store_true',
                   help='replay the final cases from the files, omitting exhaustive scans')
    p.add_argument('--write',action='store_true',help='regenerate finite records')
    args=p.parse_args()
    if args.quick and (args.plain or args.write):
        p.error('quick is a read-only replay')
    for n in ([27,32] if args.case=='both' else [int(args.case)]):
        f=Path(__file__).resolve().parents[1]/'results'/('moser'+str(n)+'.json')
        if args.quick:
            (quick27 if n==27 else quick32)(json.loads(f.read_text(encoding='utf-8')))
            continue
        if n==27:
            data=dict(n=27,s=6,missing=4,eight=example8(),stages=check27(plain=args.plain)[2])
        else:
            data=dict(n=32,s=10,missing=6,stages=check32(plain=args.plain))
        canon=json.dumps(data,indent=2,sort_keys=True)+'\n'
        if args.write:
            f.parent.mkdir(parents=True,exist_ok=True)
            f.write_text(canon,encoding='utf-8',newline='\n')
            print('WROTE',f.name)
        assert json.loads(canon)==json.loads(f.read_text(encoding='utf-8'))
        print('MATCH',f.name,flush=True)


if __name__=='__main__':
    main()
