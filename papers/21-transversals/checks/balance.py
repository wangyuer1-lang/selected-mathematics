"""Integer checks for the contraction identity and the load bound in 84_Balance."""
import itertools as it
import json,sys
from collections import defaultdict
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from random import Random
def bits(a):
    while a:
        yield a & -a
        a &= a-1
def subsets(k,r):
    return [sum(1<<i for i in a) for a in it.combinations(range(k),r)]
def n2(z):
    a,b=z
    return a*a+b*b
def multiply(z,w):
    a,b=z
    c,d=w
    return (a*c-b*d,a*d+b*c)
def add(t,k,z):
    a,b=t.get(k,(0,0))
    t[k]=(a+z[0],b+z[1])
def conv(f,g):
    h={}
    for i,x in f.items():
        for j,y in g.items():
            if not i&j:add(h,i|j,multiply(x,y))
    return sum(map(n2,h.values()))
def norms(f):
    p=defaultdict(int)
    for i,x in f.items():
        for j in bits(i):p[j]+=n2(x)
    return sum(map(n2,f.values())),p
def factor(m,n,d):
    return 1+sum(comb(m-1,q)*comb(n-1,q) for q in range(d))
def check(f,g):
    assert f and g
    m=next(iter(f)).bit_count()
    n=next(iter(g)).bit_count()
    assert all(i.bit_count()==m and n2(v)>0 for i,v in f.items())
    assert all(i.bit_count()==n and n2(v)>0 for i,v in g.items())
    output=conv(f,g)
    contractions={}
    d=0
    for a,x in f.items():
        for b,(c,e) in g.items():
            t=a&b
            d=max(d,t.bit_count())
            z=multiply(x,(c,-e))
            while True:
                add(contractions,(a^t,b^t),z)
                if not t:break
                t=(t-1)&a&b
    signed=sum((-1)**((i&j).bit_count())*n2(z) for (i,j),z in contractions.items())
    assert output==signed
    u,p=norms(f)
    v,r=norms(g)
    overlap=sum(p[i]*r.get(i,0) for i in p)
    assert output>=u*v-factor(m,n,d)*overlap
    for a,b in [(1,0),(0,1),(2,5),(4,4)]:
        peak=max(a*p.get(i,0)*v+b*r.get(i,0)*u for i in p.keys()|r.keys())
        assert overlap*(a*m+b*n)<=m*n*peak
    return d,output
def sampling():
    rng=Random(14122026)
    trials=zeros=0
    for k in range(2,10):
        for m in range(1,min(5,k)+1):
            for n in range(1,min(5,k)+1):
                for p in (1,4,12):
                    def arr(r):
                        t=subsets(k,r)
                        z={i:(rng.randrange(-3,4),rng.randrange(-3,4)) for i in t if rng.randrange(p)==0}
                        z={i:x for i,x in z.items() if n2(x)}
                        return z or {rng.choice(t):(1,2)}
                    d,h=check(arr(m),arr(n))
                    trials+=1
                    zeros+=int(h==0)
    return dict(trials=trials,vanishing=zeros)
def pairing(t):
    if not t:
        yield ()
        return
    for j in range(1,len(t)):
        for u in pairing(t[1:j]+t[j+1:]):
            yield ((t[0],t[j]),)+u
def block(n):
    h=defaultdict(int)
    for j,w in enumerate(pairing(tuple(1<<i for i in range(2*n)))):
        for s in range(1<<n):
            a=sum(pair[s>>i&1] for i,pair in enumerate(w))
            h[a]+=(-1)**s.bit_count()*(1<<j)
    assert set(h)==set(subsets(2*n,n)) and all(h.values())
    assert not conv({1<<i:(1,0) for i in range(2*n)},{i:(x,0) for i,x in h.items()})
    return h
def cover(F,k):
    for t in range(1,k+1):
        for mask in subsets(k,t):
            if all(a&mask for a in F):return t
    raise AssertionError
def examples():
    rows=[]
    for n in range(1,5):
        h=block(n)
        for m in range(1,6):
            k=2*m*n
            if k>25 or (2*n)**m*len(h)*m>500000:continue
            f={sum(1<<(i*2*n+b) for i,b in enumerate(a)):(1,0)
               for a in it.product(range(2*n),repeat=m)}
            g={a<<(2*n*i):(x,0) for i in range(m) for a,x in h.items()}
            assert conv(f,g)==0
            if len(f)*len(g)<50000:assert check(f,g)==(1,0)
            loads=[Q(sum(1 for a in g if a>>j&1),comb(2*n-1,n-1)) for j in range(k)]
            assert all(w==1 for w in loads)
            a=m*n+m+n-1
            if k<=16:assert cover(f.keys()|g.keys(),k)==a
            rows.append(dict(m=m,n=n,sites=k,edgesF=len(f),edgesG=len(g),load=sum(map(int,loads)),
                             transversal=a,exhaustiveCover=k<=16))
    return rows
def main():
    if not __debug__:raise RuntimeError("assertions required")
    record=dict(samples=sampling(),blocks=examples(),constants=[])
    for m in range(1,31):
        for n in range(m,31):
            c=factor(m,n,m)
            assert c==1+comb(m+n-2,m-1)
            if n<=8:record['constants'].append([m,n,c,m*n*c-int(m>=2)])
    data=json.dumps(record,indent=2,sort_keys=True)+'\n'
    path=Path(__file__).resolve().parent/'expected'/'balance.json'
    assert path.read_text(encoding='utf-8')==data
    print('PASS',record['samples'],len(record['blocks']),'block examples',
          sum(e['exhaustiveCover'] for e in record['blocks']),'exhaustive covers')
if __name__=='__main__':main()
