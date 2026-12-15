"""Finite checks for ACR-P00A. Python standard library only, no input files."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import prod
import sys

def subchoices(ls):
    for k in range(len(ls)+1):
        yield from combinations(ls,k)

def drop(x,i):
    return x[:i]+x[i+1:]

def comps(vs,edges):
    adj={v:set() for v in vs}
    for x,y in edges:
        if x in adj and y in adj:
            adj[x].add(y)
            adj[y].add(x)
    done=set()
    out=[]
    for v in adj:
        if v in done:continue
        cc={v}
        todo=[v]
        while todo:
            w=todo.pop()
            for u in adj[w]-cc:
                cc.add(u)
                todo.append(u)
        done |= cc
        out.append(cc)
    return out

def report_links(A,B):
    # All examples here have 0/1 reports. This makes every matched edge forced.
    assert len(A)==len(B)>0 and not A&B
    d=len(next(iter(A)))
    for i in range(d):
        left={drop(x,i):x for x in A}
        right={drop(x,i):x for x in B}
        assert len(A)==len(left)==len(right) and left.keys()==right.keys()
        yield [(right[x],left[x]) for x in sorted(left)]

def connected(A,B):
    es=list(report_links(A,B))
    assert len(comps(A|B,sum(es,[])))==1
    return es

def cube(x,y,sign):
    parts=[set(),set()]
    for bits in product((0,1),repeat=3):
        tr=tuple((x,y)[b][j] for j,b in enumerate(bits))
        parts[(sum(bits)+sign)%2].add(tr)
    return tuple(parts)

def signed_sum(ts):
    cnt=Counter()
    for A,B in ts:
        cnt.update(A)
        cnt.subtract(B)
    assert all(abs(u)<=1 for u in cnt.values())
    return ({x for x in cnt if cnt[x]==1},{x for x in cnt if cnt[x]==-1})

def make_layers(roots):
    T=cube((0,0,0),(1,1,1),0)
    branches=[]
    for j,x in enumerate(roots):
        y=(2*j+2,)*3
        z=(2*j+3,)*3
        s=int(x in T[0])
        a,b=cube(x,y,s),cube(y,z,s)
        R=signed_sum([a,b])
        assert len(R[0])==7
        branches.append(R)
    U=signed_sum([T,*branches])
    assert len(U[0])==4+6*len(roots)
    # Put each trade in one first-coordinate layer.
    return [U,T[::-1],*(R[::-1] for R in branches)]

def check_cancel(layers,arrows):
    # Here 1 is the only node classed as small. For a unique source the
    # projection exactly reconstructs the input even with disconnected residue.
    src={a for a,b,tr in arrows if b==1}
    if len(src)!=1:return None
    i,=src
    inputs={tr for a,b,tr in arrows if (a,b)==(i,1)}
    returns={tr for a,b,tr in arrows if (a,b)==(1,i)}
    exits={tr for a,b,tr in arrows if a==1 and b!=i}
    LA,LB=layers[i]
    assert inputs==layers[1][0] and exits and inputs<=LB and returns<=LA
    A,B=signed_sum([layers[i],layers[1]])
    assert A==LA-returns and B==(LB-inputs)|exits
    # In these examples there are no repeated triples in the residue.
    rs=comps(A|B,sum(report_links(A,B),[]))
    for comp in rs:
        connected(A&comp,B&comp)
        assert comp & exits
    assert (A|returns,B-exits|inputs)==layers[i]
    assert len(A)==len(LA)-len(returns)
    return len(returns),len(rs)

def selection(layers,arrows):
    # Check a separate inequality for every position. This implies the weighted
    # inequalities for all nonnegative weights on positions, including equalities.
    big=[x for x in range(len(layers)) if x!=1]
    src={a for a,b,tr in arrows if b==1}
    rho=F(1,7)
    paid=[F(0) for a,b,tr in arrows]
    old=[F(0) for i in layers]
    total=F(0)
    for subset in subchoices(big):
        I=set(subset)
        prob=rho**len(I)*(1-rho)**(len(big)-len(I))
        total+=prob
        touched=bool(I&src)
        used=set()
        for i in I|({1} if touched else set()):
            old[i]+=prob
            used.update((i,)+t for t in layers[i][0])
        for j,(a,b,tr) in enumerate(arrows):
            if b==1:continue
            if a==1 and touched and len(src)==1 and b in src:
                paid[j]+=prob # compression, no new row requested
                assert (b,)+tr in used
            elif b not in I and (a in I or (a==1 and touched)):
                assert (b,)+tr not in used
                assert tr in layers[b][0]
                used.add((b,)+tr)
                paid[j]+=prob
    assert total==1 and min(old)>=rho
    assert all(paid[j]>=rho*(1-rho) for j,(a,b,tr) in enumerate(arrows) if b!=1)
    # Actual first-coordinate histogram, including the uniform reserve.
    n=32
    k=sum(len(A) for A,B in layers)
    den=1+sum(F(len(layers[j][0]),k) for j in big)
    pi=[(F(1,n)+(F(len(layers[j][0]),k) if j in big else 0))/den for j in range(n)]
    assert sum(pi)==1
    for j in big:
        assert pi[j]>=F(len(layers[j][0]),2*k)
    assert min(pi)>=F(1,2*n)
    return 2**len(big)

def trade_checks():
    counts=Counter()
    events=Counter()
    selections=0
    roots0=list(product((0,1),repeat=3))
    for roots in subchoices(roots0):
        if not roots:continue
        layers=make_layers(roots)
        for A,B in layers:connected(A,B)
        A,B=[{(j,)+x for j,t in enumerate(layers) for x in t[b]} for b in (0,1)]
        es=connected(A,B)
        arrows=[(x[0],y[0],x[1:]) for x,y in es[0]]
        assert all(a!=b for a,b,tr in arrows)
        result=check_cancel(layers,arrows)
        events[result]+=1
        if all(sum(x)%2==0 for x in roots):
            b=len(roots)
            assert result==(4-b,b)
            counts[b]+=1
        selections+=selection(layers,arrows)
    print("4D connected trades",sum(events.values()),"selection subsets",selections)
    print("Unique sources: (return count, residual component count) -> number",
          sorted((k,v) for k,v in events.items() if k is not None))
    print("Multiple sources",events[None],"pure positive attachments",dict(counts))
    assert sum(counts.values())==15 and sum(events.values())==255

def pairings(indices,edges):
    if not indices:
        yield edges
    else:
        a=indices[0]
        for j in range(1,len(indices)):
            yield from pairings(indices[1:j]+indices[j+1:],edges+[(a,indices[j])])

def maps():
    # Oriented polygon pairings. Two independent descriptions of its vertices.
    for e in range(1,8):
        counts=Counter()
        for pairs in pairings(tuple(range(2*e)),[]):
            n=2*e
            inv={}
            ids=[]
            for a,b in pairs:
                inv[a],inv[b]=b,a
                ids.extend([(a,(b+1)%n),(b,(a+1)%n)])
            v=len(comps(range(n),ids))
            done=set()
            cycles=0
            for i in range(n):
                if i in done:continue
                cycles+=1
                while i not in done:
                    done.add(i)
                    i=(inv[i]+1)%n
            assert cycles==v
            assert 1<=v<=e+1 and (e+1-v)%2==0
            counts[v]+=1
        assert sum(counts.values())==prod(range(1,2*e,2))
        print("Polygon",2*e,"sides. Formal vertices -> pairings",sorted(counts.items()))

def main():
    print("Python",sys.version.split()[0])
    trade_checks()
    maps()
    print("PASS. Finite illustrations only.")

if __name__=='__main__':main()
