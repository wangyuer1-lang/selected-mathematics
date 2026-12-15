"""Exact finite checks for the manuscript on Pouzet's two-by-two problem.

Run without -O. The default compares the recomputation with the JSON record.
The argument for arbitrary fields and arbitrary set sizes is in the paper.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path
import json
import sys

# a+b*w, w^2+w+1=0.
Z=(0,0)
ONE=(1,0)
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def scale(x,t):return tuple(t*z for z in x)
def times(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c-b*d
def convolve(f,g,S):
    values=[]
    for e in combinations(S,2):
        t=tuple(i for i in S if i not in e)
        values.append(times(f.get(e,Z),g.get(t,Z)))
    return values
def four(f,g,n,p=0):
    hist=Counter()
    for S in combinations(range(n),4):
        terms=convolve(f,g,S)
        s=tuple(map(sum,zip(*terms)))
        assert (s==Z if not p else all(v%p==0 for v in s)),(p,S,s)
        hist[sum(v!=Z for v in terms)]+=1
    assert sum(hist.values())==comb(n,4)
    return {str(k):v for k,v in sorted(hist.items())}
def covers(n,edges):
    counts=[0]*(n+1)
    for s in range(1<<n):
        if all((s>>a|s>>b)&1 for a,b in edges):
            counts[s.bit_count()]+=1
    return counts
def block(start,weights):
    return {tuple(sorted((start+(a^j),start+(b^j)))):c for a,b,c in
            [(0,1,weights[0]),(0,2,weights[1]),(0,3,weights[2])] for j in range(4)}
def example(b):
    if b==4:
        f=block(0,[ONE,ONE,(-2,0)])|block(4,[ONE,ONE,(-2,0)])
        g={(i,j):ONE for i in range(4)for j in range(4,8)}
        assert not set(f)&set(g)
    else:
        f={};g={}
        for start,t in ((0,1),(5,-1)):
            h=block(start,[ONE,(0,1),(-1,-1)])
            h.update({(start+j,start+4):ONE for j in range(4)})
            assert len(h)==10
            f.update(h)
            g.update({k:scale(x,t)for k,x in h.items()})
        assert set(f)==set(g)
    n=2*b
    hist=four(f,g,n)
    e=set(f)|set(g)
    cover=covers(n,e)
    assert next(i for i,v in enumerate(cover)if v)==(7 if b==4 else 8)
    assert cover==([0]*7+[8,1] if b==4 else [0]*8+[25,10,1])
    return dict(n=n,weights=[[i,j,*f.get((i,j),Z),*g.get((i,j),Z)]for i,j in sorted(e)],
                countsByNonzeroTerms=hist,coverCounts=cover)
def exceptional(p,m):
    A=range(m);B=range(m,2*m)
    if p==2:
        n=3*m
        f={ij:ONE for ij in product(A,B)}
        g={ij:ONE for ij in product(A,range(2*m,3*m))}
    else:
        n=2*m
        f={ij:ONE for ij in combinations(A,2)}
        g={ij:ONE for ij in product(A,B)}
    assert set(f).isdisjoint(g)
    return [p,m,four(f,g,n,p)]

def rank_mod(rows,p):
    """Incremental elimination on a sparse matrix over the prime field."""
    echelon={}
    for row in rows:
        while row:
            c=min(row)
            if c not in echelon:
                t=pow(row[c],-1,p)
                echelon[c]={j:(v*t)%p for j,v in row.items()}
                break
            u=row[c]
            for j,v in echelon[c].items():
                w=(row.get(j,0)-u*v)%p
                if w:row[j]=w
                elif j in row:del row[j]
    return len(echelon)
def syzygy(v,p):
    # Build the original map (P,Q) -> XP+YQ directly, before choosing anchors.
    n=len(v)
    labels={e:2*i for i,e in enumerate(combinations(range(n),2))}
    def rows():
        for t in combinations(range(n),3):
            r={}
            for j in t:
                c=labels[tuple(i for i in t if i!=j)]
                for a,b in enumerate(v[j]):
                    if b:r[c+a]=b
            yield r
    return 2*len(labels)-rank_mod(rows(),p)
def rows_and_exceptions(p):
    directions=[(1,i)for i in range(p)]+[(0,1)]
    stats=Counter()
    # Any ordering of the neighbours just permutes rows and columns.
    for d in (8,9,10):
        for mult in combinations_with_replacement(range(p+1),d):
            counts=Counter(mult)
            if max(counts.values())>4:continue
            # Exhaust the multiplicity vectors at p=5, sample p=7 deterministically.
            if p>5 and ((sum(mult)*3+mult[1])%11):continue
            v=[directions[i]for i in mult]+[Z]
            nullity=syzygy(v,p)
            outside=nullity-len(v)
            assert outside==(2*sum(n==4 for n in counts.values())if d==8 else 0),(p,mult,nullity)
            stats[f'd{d} extra{outside}']+=1
    return dict(sorted(stats.items()))
def scalar_fields():
    ans=[]
    for p in (5,7,11,13,17,19,23,29,31,37,41,43):
        roots=[i for i in range(p)if (i*i+i+1)%p==0]
        found=[]
        for t in range(1,p):
            a,b,c=1,t,(-1-t)%p
            if not c:continue
            w=block(0,[(a,0),(b,0),(c,0)])
            w.update({(j,4):ONE for j in range(4)})
            if all(sum(x for x,y in convolve(w,w,S))%p==0 for S in combinations(range(5),4)):
                found.append(t)
        assert roots==found
        ans.append([p,roots])
    return ans
def four_neighbours():
    count=0
    for p in (5,7,11,13,17):
        for c in product(range(p),repeat=4):
            if any((a+b)%p==0 for a,b in combinations(c,2)):continue
            if sum(a*b for a,b in combinations(c,2))%p:continue
            alive={c[i] for i in range(4) if (sum(c)-c[i])%p}
            assert len(alive)>=2
            count+=1
    return count
def colours():
    sizes=list(v for v in combinations_with_replacement(range(1,5),3) if sum(v)==9)
    assert sizes==[(1,4,4),(2,3,4),(3,3,3)]
    checked=0
    for p in (5,7,11,13):
        for a,b,c,d in product(range(1,p),repeat=4):
            if a==b or c==d:continue
            ratios={j*pow(i,-1,p)%p for i in (a,b)for j in (c,d)}
            if len(ratios)<=2:
                assert (a+b)%p==(c+d)%p==0
                checked+=1
    return dict(typeSizes=sizes,swaps=checked)
def main():
    if not __debug__:raise RuntimeError('assertions must be enabled')
    results=dict(seven=example(4),eight=example(5),
                 smallCharacteristic=[exceptional(p,m)for p in (2,3)for m in (2,4,8)],
                 fiveVertexRoots=scalar_fields(),
                 relationRanks={str(p):rows_and_exceptions(p) for p in (5,7)},
                 fourNeighbourTests=four_neighbours(),colours=colours())
    txt=json.dumps(results,sort_keys=True,indent=2)+'\n'
    path=Path(__file__).resolve().parent/'expected'/'transversal.json'
    assert path.read_text(encoding='utf-8')==txt
    print('PASS',results['relationRanks'],results['fourNeighbourTests'],results['colours'])
    for k in ('seven','eight'):print(k,results[k]['countsByNonzeroTerms'],results[k]['coverCounts'])
if __name__=='__main__':main()
