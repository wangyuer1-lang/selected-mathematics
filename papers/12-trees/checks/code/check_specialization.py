"""Exact diagnostic: linear E-to-CSF compatibility on all simple graphs up to n=6.
Standard library only. This checks linear relations, not invariant collisions.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
from functools import lru_cache
from pathlib import Path
import json,math,time

def canon(n,edges):
    deg=[0]*n
    for u,v in edges:deg[u]+=1;deg[v]+=1
    cells=[[i for i,d in enumerate(deg) if d==k] for k in sorted(set(deg))]
    best=None
    for ps in product(*(permutations(c) for c in cells)):
        order=sum((tuple(p) for p in ps),())
        inv={v:i for i,v in enumerate(order)}
        code=tuple(sorted(tuple(sorted((inv[u],inv[v]))) for u,v in edges))
        if best is None or code<best:best=code
    return best

def enumerator(n,edges):
    adj=[0]*n
    for u,v in edges:adj[u]|=1<<v;adj[v]|=1<<u
    @lru_cache(None)
    def dp(mask):
        if not mask:return {():1}
        out=defaultdict(int)
        for v in range(n):
            if mask>>v&1:
                rest=mask^(1<<v);a=(rest&adj[v]).bit_count()
                for w,c in dp(rest).items():out[w+(a,)]+=c
        return dict(out)
    return dp((1<<n)-1)

def csf(n,edges):
    """Coefficients in the augmented monomial symmetric basis."""
    adj=[set() for _ in range(n)]
    for u,v in edges:adj[u].add(v);adj[v].add(u)
    out=Counter()
    def rec(v,blocks):
        if v==n:out[tuple(sorted(map(len,blocks)))]+=1;return
        for b in blocks:
            if not adj[v].intersection(b):
                b.add(v);rec(v+1,blocks);b.remove(v)
        blocks.append({v});rec(v+1,blocks);blocks.pop()
    rec(0,[])
    return out

def add_scaled(a,b,c):
    for k,v in b.items():
        a[k]=a.get(k,0)+c*v
        if not a[k]:del a[k]

def run(max_n=6):
    prev=[()];summary=[];witnesses=[]
    for n in range(1,max_n+1):
        graphs=sorted({canon(n,e+tuple((v,n-1) for v in range(n-1) if mask>>v&1)) for e in prev for mask in range(1<<(n-1))})
        prev=graphs;basis={};rank=0;rels=0
        xs=[csf(n,e) for e in graphs]
        for j,e in enumerate(graphs):
            col={k:Fraction(v) for k,v in enumerator(n,e).items()};rel={j:Fraction(1)}
            while col:
                p=min(col)
                if p in basis:
                    b,r=basis[p];factor=-col[p];add_scaled(col,b,factor);add_scaled(rel,r,factor)
                else:
                    factor=col[p];col={k:v/factor for k,v in col.items()};rel={k:v/factor for k,v in rel.items()}
                    basis[p]=(col,rel);rank+=1;break
            if not col:
                rels+=1;res={}
                for i,c in rel.items():add_scaled(res,xs[i],c)
                if res:
                    den=math.lcm(*(v.denominator for v in rel.values()))
                    terms=[{'coefficient':int(c*den),'edges':graphs[i]} for i,c in sorted(rel.items())]
                    witness={'n':n,'terms':terms,'csf_residual':{str(k):str(v*den) for k,v in res.items()}}
                    witnesses.append(witness)
        row={'n':n,'graphs':len(graphs),'rank':rank,'linear_relations':rels,'incompatible_relations':sum(w['n']==n for w in witnesses)}
        summary.append(row);print(row,flush=True)
        if witnesses:break
    data={'summary':summary,'witnesses':witnesses}
    out=Path(__file__).resolve().parent/'output';out.mkdir(exist_ok=True)
    (out/'specialization_scan.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    return data
if __name__=='__main__':run()
