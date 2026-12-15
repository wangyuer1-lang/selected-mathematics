"""Independent P3 audit. Standard library, writes only next to this script."""
from functools import lru_cache
from collections import defaultdict, Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial, comb
from pathlib import Path
import json

@lru_cache(None)
def trees(n):
    if n==1:return ((),)
    return tuple(forests(n-1))
@lru_cache(None)
def forests(n):
    if n==0:return ((),)
    return tuple((t,)+rest for s in range(1,n+1) for t in trees(s) for rest in forests(n-s))
def size(t):return 1+sum(map(size,t))
def signature(t):return (size(t),)+sum((signature(c) for c in t),())
def word(t):return sum((word(c) for c in t),())+(len(t),)
@lru_cache(None)
def lie(t):
    d={(len(t),):1}
    for child in reversed(t):
        r=defaultdict(int)
        for a,c in lie(child).items():
            for b,e in d.items():r[a+b]+=c*e;r[b+a]-=c*e
        d={w:c for w,c in r.items() if c}
    return d
@lru_cache(None)
def epsilon(n):
    ts=sorted(trees(n),key=signature)
    coeff=[]
    for i,s in enumerate(ts):
        row=[lie(t).get(word(s),0) for t in ts]
        assert row[i]==1 and all(v==0 for v in row[i+1:])
        coeff.append(Fraction(1,factorial(n))-sum(row[j]*coeff[j] for j in range(i)))
    e=defaultdict(Fraction)
    for c,t in zip(coeff,ts):
        for w,a in lie(t).items():e[w]+=c*a
    return {w:c for w,c in e.items() if c}
@lru_cache(None)
def erase(w):
    n=len(w);r=sum(w)-(n-1)
    if r<0:return r,Fraction(0)
    value=sum(c*prod_choose(w,b) for b,c in epsilon(n).items() if all(x>=y for x,y in zip(w,b)))
    return r,value

def prod_choose(a,b):
    out=1
    for x,y in zip(a,b):out*=comb(x,y)
    return out
@lru_cache(None)
def cob_words(w,k):
    if k==0:return {(w,):1}
    out=defaultdict(int)
    for i in range(1,len(w)):
        a,b=w[:i],w[i:]
        for rest,c in cob_words(b,k-1).items():out[(a,)+rest]+=c
        for rest,c in cob_words(a,k-1).items():out[(b,)+rest]-=c
    return {w:c for w,c in out.items() if c}

def graph_law(n,edges,weights):
    law=Counter()
    for p in permutations(range(n)):
        pos={v:i for i,v in enumerate(p)};w=[weights[v] for v in p]
        for u,v in edges:w[max(pos[u],pos[v])]+=1
        law[tuple(w)]+=1
    return law

def connected(vertices,edges):
    if not vertices:return False
    seen={next(iter(vertices))}
    while True:
        new=seen|{v for u,v in edges if u in seen and v in vertices}|{u for u,v in edges if v in seen and u in vertices}
        if new==seen:return seen==vertices
        seen=new

def histories(vertices,edges,k):
    if k==0:
        yield (vertices,),()
        return
    vs=sorted(vertices)
    for mask in range(1,(1<<len(vs))-1):
        a=frozenset(v for j,v in enumerate(vs) if mask>>j&1);b=vertices-a
        if not connected(a,edges) or not connected(b,edges):continue
        cross=[(u,v) if u in a else (v,u) for u,v in edges if (u in a and v in b) or (v in a and u in b)]
        assert len(cross)==1
        for tail,cuts in histories(b,edges,k-1):yield (a,)+tail,(cross[0],)+cuts

def pruning_check(n,edges,weights,k):
    left=defaultdict(Fraction)
    for w,mult in graph_law(n,edges,weights).items():
        for tensor,co in cob_words(w,k).items():
            scalar=Fraction(mult*co);exponents=[]
            for piece in tensor:
                r,v=erase(piece);scalar*=v;exponents.append(r)
                if not scalar:break
            if scalar:left[tuple(map(len,tensor)),tuple(exponents)]+=scalar
    right=defaultdict(int)
    count=0
    for parts,cuts in histories(frozenset(range(n)),edges,k):
        count+=1
        base=[sum(weights[v] for v in p) for p in parts]
        poly={tuple(base):1}
        for i,(a,b) in enumerate(cuts):
            j=next(j for j,p in enumerate(parts) if b in p)
            assert j>i and a in parts[i]
            nxt=defaultdict(int)
            for power,c in poly.items():
                q=list(power);q[j]+=1;nxt[tuple(q)]+=c
                q=list(power);q[i]+=1;nxt[tuple(q)]-=c
            poly={w:c for w,c in nxt.items() if c}
        for power,c in poly.items():right[tuple(map(len,parts)),power]+=c
    l={w:c for w,c in left.items() if c};r={w:c for w,c in right.items() if c}
    assert l==r,(n,weights,k,l,r)
    return {'n':n,'edges':edges,'weights':weights,'cut_depth':k,'histories':count,'nonzero_scalar_coordinates':len(l),'equal':True}

def main():
    dims=[]
    for n in range(1,8):
        epsilon(n)
        ts=trees(n)
        assert len(ts)==comb(2*n-2,n-1)//n
        dims.append(len(ts))
    cases=[(3,[(0,1),(1,2)],[0,1,2]),(4,[(0,1),(1,2),(2,3)],[1,0,2,1]),(5,[(0,1),(0,2),(0,3),(3,4)],[0,1,2,1,0]),(6,[(0,1),(1,2),(2,3),(3,4),(4,5)],[0,1,0,2,0,1])]
    checks=[]
    for n,e,w in cases:
        for k in range(1,n):checks.append(pruning_check(n,e,w,k))
    out={'critical_pairing_dimensions':dims,'critical_pairings_unitriangular':True,'epsilon_constructed_by_exact_rational_solving':True,'pruning_scope':'Independent direct iterated antisymmetric deconcatenation, followed by exact critical epsilon after lowering, compared with enumeration of connected right-pruning histories. Scalar contraction in every length/power coordinate; not full tensor verification.','pruning_checks':checks}
    (Path(__file__).resolve().parent/'output'/Path(__file__).with_suffix('.json').name).write_text(json.dumps(out,indent=2),encoding='utf8')
    print('PASS unitriangular critical pairings n=1..7:',dims)
    print('PASS exact scalar-contracted pruning:',len(checks),'cases, depths through',max(c['cut_depth'] for c in checks))
if __name__=='__main__':main()
