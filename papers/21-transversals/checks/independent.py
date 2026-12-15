"""Exact checks for independent supports. Uses only the Python standard library."""
import itertools as it
from collections import defaultdict
from pathlib import Path
import sys,json
def pairs(t):
    if not t:
        yield ()
        return
    for j in range(1,len(t)):
        for q in pairs(t[1:j]+t[j+1:]):yield ((t[0],t[j]),)+q
def masks(k,n):
    return (sum(1<<i for i in a) for a in it.combinations(range(k),n))
def coeff(n):
    h=defaultdict(int)
    for j,p in enumerate(pairs(tuple(1<<i for i in range(2*n)))):
        for k in range(1<<n):
            h[sum(t[k>>i&1] for i,t in enumerate(p))]+=(-1)**k.bit_count()*(1<<j)
    assert all(h.values()) and set(h)==set(masks(2*n,n))
    return h
def example(n,cliques):
    f={}
    g={}
    if cliques:
        for j in range(n):
            for i,k in it.combinations(range(4),2):
                f[((1<<i)+(1<<k))<<(4*j)]=(1,1,-2)[(i^k)-1]
        for a in it.product(range(4),repeat=n):
            g[sum(1<<(4*j+i)for j,i in enumerate(a))]=1
    else:
        for i in range(2*n):
            for k in range(2*n,4*n):f[(1<<i)+(1<<k)]=1
        for a,x in coeff(n).items():g[a]=x;g[a<<(2*n)]=x
    return f,g
def verify(n,cliques):
    f,g=example(n,cliques)
    sums=defaultdict(int)
    for a,x in f.items():
        for b,y in g.items():
            assert (a&b).bit_count()<2
            if not a&b:sums[a|b]+=x*y
    assert not any(sums.values())
    # The order of a largest subset containing no supported set is n-1.
    if n<=4:
        ed=f.keys()|g.keys()
        hit=lambda v:any(v&w==w for w in ed)
        assert all(hit(v) for v in masks(4*n,n))
        assert any(not hit(v) for v in masks(4*n,n-1))
    return dict(n=n,graph='cliques' if cliques else 'bipartite',
                pairs=len(f),sets=len(g),nonemptySums=len(sums),tau=3*n+1,enumerated=n<=4)
def complement(t):
    mask=(1<<len(t))-1
    return tuple(mask^v^(1<<i) for i,v in enumerate(t))
def local(t):
    # Linear annihilator bound for an independent set with all pairs in g.
    for x in range(256):
        if x.bit_count()<3:continue
        if any(t[i]&x for i in range(8) if x>>i&1):continue
        for v in t:
            s=(v&x).bit_count()
            if s and (s<2*x.bit_count()-4 or s>4):return False
    return True
def graph_search():
    # In an extremal 8-site example every pair belongs to exactly one support.
    # A four-set with exactly one contributing allocation cannot sum to zero.
    partial=[()]
    counts=[]
    for n in range(1,9):
        triples=list(it.combinations(range(n-1),3))
        def allowed(t,a):
            for i,j,k in triples:
                s=(((a>>i)^(t[j]>>k))&1)+(((a>>j)^(t[i]>>k))&1)+(((a>>k)^(t[i]>>j))&1)
                if s==1:return False
            return True
        partial=[tuple(v+(((a>>i)&1)<<(n-1)) for i,v in enumerate(t))+(a,)
                 for t in partial for a in range(1<<(n-1)) if allowed(t,a)]
        counts.append(len(partial))
    final={t for t in partial if any(t) and any(complement(t)) and local(t) and local(complement(t))}
    graphs=set()
    for y in masks(8,4):
        side=tuple((y^255 if y>>i&1 else y) for i in range(8))
        graphs.add(side)
    assert len(graphs)==35 and final==graphs|set(map(complement,graphs))
    return dict(labelled=1<<28,counts=counts,survivors=len(final),bipartite=len(graphs),twoCliques=len(final)-len(graphs))
def hall():
    trials=0
    for k in range(1,6):
        edges=list(it.combinations(range(k),2))
        for code in range(1<<len(edges)):
            adj=[0]*k
            for j,(a,b) in enumerate(edges):
                if (code>>j)&1:adj[a]|=1<<b;adj[b]|=1<<a
            nb=[0]*(1<<k)
            for j in range(1,len(nb)):nb[j]=nb[j&(j-1)]|adj[(j&-j).bit_length()-1]
            I=max((i for i,b in enumerate(nb) if not i&b),key=lambda i:i.bit_count()-nb[i].bit_count())
            P=nb[I]
            Z=((1<<k)-1)^P^I
            for i in range(len(nb)):
                if i&P==i:assert i.bit_count()<=(nb[i]&I).bit_count()
                if i&Z==i:assert i.bit_count()<=(nb[i]&Z).bit_count()
            trials+=1
    return trials
def main():
    if not __debug__:raise RuntimeError('assertions required')
    r=dict(extremal=graph_search(),decompositionGraphs=hall(),
           examples=[verify(n,c) for n in range(1,6) for c in (True,False)])
    record=json.dumps(r,sort_keys=True,indent=2)+'\n'
    path=Path(__file__).resolve().parent/'expected'/'independent.json'
    assert path.read_text(encoding='utf-8')==record
    print('PASS',r['extremal'],r['decompositionGraphs'],'decompositions',len(r['examples']),'examples')
if __name__=='__main__':main()
