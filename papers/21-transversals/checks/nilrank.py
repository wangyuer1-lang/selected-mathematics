"""Tests for powers of quadratic elements. All ring computations are integral or Eisenstein integral."""
from pathlib import Path
import itertools as it
import json,sys
from functools import lru_cache
from collections import defaultdict,Counter
from random import Random
def product(f,g):
    c=defaultdict(int)
    for i,x in f.items():
        for j,y in g.items():
            if not i&j:c[i|j]+=x*y
    return {k:v for k,v in c.items() if v}
def power(f):
    c={0:1}
    while c:
        yield c
        c=product(c,f)
def rest(f,u):
    return {i:x for i,x in f.items() if not i&u}
def co(f,u,v):
    return {i^v:x for i,x in f.items() if i&u==v}
def cover(e):
    @lru_cache(None)
    def rec(s):
        if not s:return 0
        bits=[1<<i for i in range(s[0].bit_length()) if s[0]>>i&1]
        return 1+min(rec(tuple(j for j in s if not j&a)) for a in bits)
    return rec(tuple(sorted(set(e))))
def testpowers():
    hist=Counter(); tests=0
    E=[(1<<i)+(1<<j) for i,j in it.combinations(range(5),2)]
    # Only supports can change the minimum cover.
    sizes={a:cover([e for i,e in enumerate(E) if a>>i&1]) for a in range(1<<10)}
    for w in it.product((-1,0,1),repeat=10):
        f={i:x for i,x in zip(E,w) if x}
        u=list(power(f))
        top=u[-1]
        k=len(u)-1
        tau=sizes[sum(1<<j for j,x in enumerate(w) if x)]
        assert tau<=4*k
        hist[k,tau]+=1
        t=next(iter(top));I=31^t
        for j in range(5):
            if I>>j&1:
                assert not product(co(f,I,1<<j),rest(top,I))
                tests+=1
    return dict(graphs=sum(hist.values()),links=tests,
                distribution=[[a,b,c]for (a,b),c in sorted(hist.items())])
def coretests():
    rng=Random(15122026)
    tested=0
    for m in range(1,5):
        for n in range(1,5):
            for k in range(16):
                # Common private sites supplied by the two opposite linear factors.
                def randform(r,d):
                    sets=[sum(1<<j for j in s)for s in it.combinations(range(2,2+d),r)]
                    return {a:rng.choice([-3,-1,1,4])for a in rng.sample(sets,min(len(sets),k+1))}
                f=product({1:1,2:1},randform(m-1,8))
                g=product({1:1,2:-1},randform(n-1,8))
                assert not product(f,g)
                C=rng.choice(list(g))
                chain=list(power(rest(f,C)))
                assert len(chain)<=n+1
                for a in range(C+1):
                    if a&C!=a:continue
                    r=a.bit_count()+1
                    if r<len(chain):assert not product(chain[r],co(g,C,a))
                    tested+=1
    for r in [1,2,5,20,128]:
        petals=[1<<(j+2) for j in range(r)]
        f=product({1:1,2:1},{x:1 for x in petals})
        g=product({1:1,2:-1},{1<<(r+2):1})
        assert not product(f,g) and not product(rest(g,1),rest(g,1))
        assert any(not b&(sum(petals)+1)for b in g)
    return dict(identities=tested,sunflower_petals=[1,2,5,20,128])
def eisen(f,g):
    c=defaultdict(lambda:(0,0))
    for i,(a,b) in f.items():
        for j,(x,y) in g.items():
            if i&j:continue
            h,l=c[i|j]
            c[i|j]=(h+a*x-b*y,l+a*y+b*x-b*y)
    return {j:z for j,z in c.items() if z!=(0,0)}
def q5(j):
    return {((1<<a)+(1<<b))<<(5*j):((1,0) if b==4 else
            [(1,0),(0,1),(-1,-1)][(a^b)-1])for a,b in it.combinations(range(5),2)}
def blocks(n):
    f={};g={0:(1,0)};w=n//2*2
    for t in range(0,w,2):
        x,y=q5(t),q5(t+1)
        assert not eisen(x,x) and not eisen(y,y)
        f.update(x);f.update(y)
        g=eisen(g,x|{i:(-a,-b)for i,(a,b)in y.items()})
    if n%2:
        x={((1<<a)+(1<<b))<<(5*w):([1,1,-2][(a^b)-1],0)for a,b in it.combinations(range(4),2)}
        f.update(x)
        g=eisen(g,{1<<(5*w+j):(1,0)for j in range(4)})
    assert g and not eisen(f,g) and all(x.bit_count()==n for x in g)
    assert all(any(b&a==a for a in f) for b in g)
    assert cover(f)==4*n-(n%2)
    return dict(n=n,pairs=len(f),sets=len(g),sites=5*w+4*(n%2),tau=cover(f))
def constants():
    a=1;c=2
    out=[[1,a,c]]
    for m in range(2,18):
        c=6 if m==2 else c+1+m+m*m*a
        a=m*(1+a)
        out.append([m,a,c])
    return out
def main():
    if not __debug__:raise RuntimeError('assertions required')
    r=dict(powers=testpowers(),core=coretests(),blocks=[blocks(n)for n in range(2,7)],coefficients=constants())
    raw=json.dumps(r,sort_keys=True,indent=2)+'\n'
    path=Path(__file__).resolve().parent/'expected'/'nilrank.json'
    assert path.read_text(encoding='utf-8')==raw
    print('PASS',r['powers']['graphs'],'graphs',r['powers']['links'],'links',r['core'])
    print([t['tau']for t in r['blocks']])
if __name__=='__main__':main()
