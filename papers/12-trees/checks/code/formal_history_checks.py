"""R8 signed histories before erasure and singleton gluing; exact arithmetic."""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product,combinations
from pathlib import Path
import hashlib,json
import independent_p3_checks as w
import additional_p3_checks as g
from direct_tree_extraction_checks import join
from proof_detail_checks import shuffle

@lru_cache(None)
def word_coordinates(word):
    return tuple((i,p[word]) for i,p in enumerate(g.all_lie_probes(len(word),sum(word))) if p.get(word))

def add_tensor(out,tensor,mult):
    coordinates=[word_coordinates(piece) for piece in tensor]
    degrees=tuple((len(piece),sum(piece)) for piece in tensor)
    for choice in product(*coordinates):
        c=mult
        for _,v in choice:c*=v
        out[degrees,tuple(i for i,_ in choice)]+=c

def signed_history(n,edges,weights,k):
    left=defaultdict(int)
    for word,mult in w.graph_law(n,edges,weights).items():
        for tensor,sgn in w.cob_words(word,k).items():add_tensor(left,tensor,mult*sgn)
    right=defaultdict(int);history_count=ghost_terms=0
    @lru_cache(None)
    def component(part,weight):
        law=g.induced_law(part,edges,weight)
        degree=(len(part),len(part)-1+sum(weight[v] for v in part))
        values=defaultdict(int)
        for word,mult in law.items():
            for i,value in word_coordinates(word):values[i]+=mult*value
        return degree,tuple((i,v) for i,v in values.items() if v)
    for parts,cuts in w.histories(frozenset(range(n)),edges,k):
        history_count+=1
        for choices in product((0,1),repeat=k): # 0: retained positive; 1: removed negative
            ghost_terms+=1;mu=list(weights);sign=(-1)**sum(choices)
            for (a,b),minus in zip(cuts,choices):mu[a if minus else b]+=1
            data=[component(p,tuple(mu)) for p in parts]
            for choice in product(*(coords for deg,coords in data)):
                c=sign
                for _,value in choice:c*=value
                right[tuple(deg for deg,_ in data),tuple(i for i,_ in choice)]+=c
    left,right=g.clean(left),g.clean(right)
    assert left==right,(n,edges,weights,k,'un-erased quotient tensor')
    return dict(n=n,edges=edges,weights=weights,k=k,histories=history_count,
                signed_terms=ghost_terms,coordinates=len(left),
                sha256=hashlib.sha256(repr(sorted(left.items())).encode()).hexdigest())

def polyadd(*terms):
    out=defaultdict(int)
    for sign,poly in terms:
        for mon,c in poly.items():out[mon]+=sign*c
    return g.clean(out)
def divided_x(poly):
    assert all(a>0 for a,b in poly)
    return {(a-1,b):v for (a,b),v in poly.items()}
def connected_poly(adj,root=None):
    return dict(Counter((len(s),len(parts)) for s,parts in g.connected_rows(range(len(adj)),adj,root)))

def singleton_checks(by):
    attachments=[(n,edges,r) for n,trees in by.items() if 2<=n<=4 for edges in trees for r in range(n)]
    identities=swaps=matches=0
    for n,trees in by.items():
        for edges in trees:
            adj=g.adjacency(n,edges);fr=connected_poly(adj)
            for A in attachments:
                na,ea,ra=A;aa=g.adjacency(na,ea);fa=connected_poly(aa);la=connected_poly(aa,ra)
                graft={}
                for a in range(n):
                    lr=connected_poly(adj,a);ta=join(edges,n,a,a,A,(1,(),0))
                    actual=connected_poly(ta)
                    expected=polyadd((1,fr),(-1,lr),(1,fa),(-1,la),(1,divided_x(g.poly_mul(lr,la))))
                    assert actual==expected
                    graft[a]=(actual,ta,lr);identities+=1
                for a,b in combinations(range(n),2):
                    swaps+=1;fta,ta,lra=graft[a];ftb,tb,lrb=graft[b]
                    difference=polyadd((1,fta),(-1,ftb))
                    factor=g.poly_mul(polyadd((1,lra),(-1,lrb)),polyadd((1,divided_x(la)),(-1,{(0,0):1})))
                    assert difference==factor
                    if g.free_code(ta,[0]*len(ta))==g.free_code(tb,[0]*len(tb)):
                        matches+=1
                        assert lra==lrb
                        assert g.rooted_code(adj,[0]*n,a)==g.rooted_code(adj,[0]*n,b)
    return identities,swaps,matches

def reduced(word):
    return {(word[:i],word[i:]):1 for i in range(1,len(word))}
def reduced_shuffle_checks():
    words=[x for n in range(1,4) for x in product((0,1),repeat=n)]
    count=0
    for f in words:
        for h in words:
            left=defaultdict(int);right=defaultdict(int)
            for word,c in shuffle(f,h).items():
                for t in reduced(word):left[t]+=c
            right[f,h]+=1;right[h,f]+=1
            for a,b in reduced(f):
                for x,c in shuffle(a,h).items():right[x,b]+=c
                for x,c in shuffle(b,h).items():right[a,x]+=c
            for a,b in reduced(h):
                for x,c in shuffle(f,a).items():right[x,b]+=c
                for x,c in shuffle(f,b).items():right[a,x]+=c
            for a,b in reduced(f):
                for c,d in reduced(h):
                    for x,u in shuffle(a,c).items():
                        for y,v in shuffle(b,d).items():right[x,y]+=u*v
            assert g.clean(left)==g.clean(right)
            count+=1
    return count

def coverage_checks():
    graphs=pairs=0
    for n in range(1,6):
        edges=list(combinations(range(n),2))
        for mask in range(1<<len(edges)):
            chosen={e for i,e in enumerate(edges) if mask>>i&1};graphs+=1
            rho=lambda s:sum(bool(set(e)&s) for e in chosen)
            for u,v in edges:
                assert rho({u})+rho({v})-rho({u,v})==int((u,v) in chosen);pairs+=1
    return graphs,pairs

def main():
    by=g.generate_free_trees(5);cases=[]
    for n,trees in by.items():
        for edges in trees:
            for weights in ([0]*n,[i%2 for i in range(n)]):
                for k in range(n+1):cases.append(signed_history(n,edges,weights,k))
    identities,swaps,matches=singleton_checks(by)
    report=dict(all_passed=True,signed_history_cases=cases,signed_history_count=len(cases),
        ghost_terms=sum(c['signed_terms'] for c in cases),
        singleton_gluing_identities=identities,singleton_swap_identities=swaps,
        isomorphic_singleton_swaps=matches,reduced_shuffle_pairs=reduced_shuffle_checks(),
        coverage_counts=coverage_checks(),
        scope='Full tensor coordinates dual to every Lyndon Lie polynomial in every occurring bidegree, before any lowering or erasure. All free trees through five vertices; zero and alternating weights; all k=0,...,n. Singleton gluing uses independently enumerated connected sets; all rooted attachments of orders two through four.')
    (Path(__file__).resolve().parent/'output/formal_history_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ('signed_history_cases','scope')},indent=2))
if __name__=='__main__':main()

