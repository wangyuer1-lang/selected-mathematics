"""Independent finite checks for P3, with explicit domains and exact arithmetic.
Uses only the standard library and sibling independent_p3_checks.py.
Run directly, or call run_checks(output_path). No source manuscripts are modified.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product, combinations
from math import factorial
from pathlib import Path
from time import perf_counter
import hashlib
import json
import independent_p3_checks as prior


def clean(d):
    return {k:v for k,v in d.items() if v}

def adjacency(n, edges):
    out=[set() for _ in range(n)]
    for u,v in edges:out[u].add(v);out[v].add(u)
    return out

def rooted_code(adj, weights, root, parent=-1):
    return (weights[root],tuple(sorted(rooted_code(adj,weights,v,root) for v in adj[root] if v!=parent)))

def free_code(adj,weights):
    return min(rooted_code(adj,weights,r) for r in range(len(adj)))

def generate_free_trees(max_n):
    """Leaf extension, canonicalized by all-root AHU. No catalog is imported."""
    by={1:[()]}
    for n in range(2,max_n+1):
        found={}
        for edges in by[n-1]:
            for v in range(n-1):
                new=tuple(edges)+((v,n-1),)
                adj=adjacency(n,new)
                found.setdefault(free_code(adj,[0]*n),new)
        by[n]=list(found.values())
    assert [len(by[n]) for n in range(1,max_n+1)]==[1,1,1,2,3,6][:max_n]
    return by

def components(vertices,adj):
    todo=set(vertices);out=[]
    while todo:
        seed=next(iter(todo));seen={seed};stack=[seed];todo.remove(seed)
        while stack:
            u=stack.pop()
            for v in adj[u]&todo:
                todo.remove(v);seen.add(v);stack.append(v)
        out.append(frozenset(seen))
    return out

def connected_rows(vertices,adj,required=None):
    """Direct connected-set data. Output selected vertices and complement sizes."""
    vs=sorted(vertices);rows=[]
    for mask in range(1,1<<len(vs)):
        selected=frozenset(v for i,v in enumerate(vs) if mask>>i&1)
        if required is not None and required not in selected:continue
        if len(components(selected,adj))!=1:continue
        sizes=tuple(sorted(map(len,components(set(vs)-selected,adj))))
        rows.append((selected,sizes))
    return rows

def poly_mul(a,b):
    out=Counter()
    for p,c in a.items():
        for q,d in b.items():out[tuple(x+y for x,y in zip(p,q))]+=c*d
    return clean(out)

def poly_sum(a,b):
    out=Counter(a);out.update(b)
    return clean(out)

def direct_rooted_poly(rows,weights,root):
    out=Counter({(0,1,0):1})
    for selected,sizes in rows:
        if root in selected:out[len(selected),len(sizes),sum(weights[v] for v in selected)]+=1
    return dict(out)

def recursive_rooted_poly(adj,weights,root,parent=-1):
    out={(0,0,0):1}
    for v in adj[root]:
        if v!=parent:out=poly_mul(out,recursive_rooted_poly(adj,weights,v,root))
    shifted={(p[0]+1,p[1],p[2]+weights[root]):c for p,c in out.items()}
    shifted[(0,1,0)]=1
    return shifted

def without_empty(poly):
    out=dict(poly);assert out.pop((0,1,0))==1
    return out

def weighted_polynomial_checks(by):
    start=perf_counter();global_poly_to_ahu={};global_ahu_to_poly={}
    global_core_to_ahu={};global_ahu_to_core={}
    totals=Counter();details=[]
    for n,graphs in by.items():
        nroot=nweight=ncentroid1=ncentroid2=0;orbit_count=0
        for edges in graphs:
            adj=adjacency(n,edges);vs=frozenset(range(n));rows=connected_rows(vs,adj)
            branch_max=[max(map(len,components(vs-{r},adj)),default=0) for r in range(n)]
            centroids=[r for r in range(n) if branch_max[r]==min(branch_max)]
            assert len(centroids) in (1,2)
            if len(centroids)==2:
                c0,c1=centroids
                half0=next(c for c in components(vs-{c1},adj) if c0 in c)
                half1=vs-half0
                assert len(half0)==len(half1)==n//2
                hrows=[connected_rows(half0,adj,c0),connected_rows(half1,adj,c1)]
            core_to_ahu={};ahu_to_core={}
            for weights in product(range(3),repeat=n):
                nweight+=1
                core=Counter((len(c),len(s),sum(weights[v] for v in c),s) for c,s in rows)
                corekey=tuple(sorted(core.items()));ahu=free_code(adj,weights)
                assert global_core_to_ahu.setdefault(corekey,ahu)==ahu,'connected-set collision across different underlying trees'
                assert global_ahu_to_core.setdefault(ahu,corekey)==corekey
                assert core_to_ahu.setdefault(corekey,ahu)==ahu,'connected-core collision across weighted AHU classes'
                assert ahu_to_core.setdefault(ahu,corekey)==corekey,'connected-core not constant on weighted AHU class'
                rootpolys=[]
                for root in range(n):
                    nroot+=1
                    direct=direct_rooted_poly(rows,weights,root)
                    recursive=recursive_rooted_poly(adj,weights,root)
                    assert direct==recursive,(n,edges,weights,root,'direct versus recursive S')
                    skey=tuple(sorted(direct.items()));rcode=rooted_code(adj,weights,root)
                    assert global_poly_to_ahu.setdefault(skey,rcode)==rcode,'S collision across weighted rooted AHU classes'
                    assert global_ahu_to_poly.setdefault(rcode,skey)==skey,'S not constant on rooted AHU class'
                    rootpolys.append(direct)
                if len(centroids)==1:
                    extracted=Counter({(0,1,0):1})
                    for (a,k,w,sizes),c in core.items():
                        if all(2*s<n for s in sizes):extracted[a,k,w]+=c
                    assert dict(extracted)==rootpolys[centroids[0]]
                    ncentroid1+=1
                else:
                    halves=[without_empty(direct_rooted_poly(hr,weights,c)) for hr,c in zip(hrows,centroids)]
                    sigma=Counter();pi=Counter()
                    for (a,k,w,sizes),c in core.items():
                        if n//2 in sizes:
                            assert sizes.count(n//2)==1
                            sigma[a,k-1,w]+=c
                        if all(s<n//2 for s in sizes):pi[a,k,w]+=c
                    assert dict(sigma)==poly_sum(*halves)
                    assert dict(pi)==poly_mul(*halves)
                    ncentroid2+=1
            assert len(core_to_ahu)==len(ahu_to_core)
            orbit_count+=len(core_to_ahu)
        totals['rooted_cases']+=nroot;totals['weighted_free_representative_assignments']+=nweight
        totals['one_centroid_assignments']+=ncentroid1;totals['two_centroid_assignments']+=ncentroid2
        totals['fixed_tree_weight_orbits']+=orbit_count
        details.append({'n':n,'free_trees':len(graphs),'rooted_cases':nroot,'weight_assignments':nweight,'fixed_tree_weight_orbits':orbit_count,'one_centroid_checks':ncentroid1,'two_centroid_checks':ncentroid2})
    return {'scope':'Every free tree of order 1 through 6, every weight vector in {0,1,2}^n, every root. Direct connected-subset S versus branch recursion, then collision comparison with weighted AHU. Core fibers compared to weighted unrooted AHU globally across all underlying trees; centroid filters independently extracted from core polynomial.','totals':dict(totals),'distinct_weighted_rooted_classes':len(global_ahu_to_poly),'by_order':details,'passed':True,'seconds':round(perf_counter()-start,3)}

@lru_cache(None)
def critical_probes(n):
    return tuple(prior.lie(t) for t in sorted(prior.trees(n),key=prior.signature))

@lru_cache(None)
def full_erasure(word):
    n=len(word);r=sum(word)-n+1
    if r<0:return r,()
    coords=[]
    for i,probe in enumerate(critical_probes(n)):
        value=sum(c*prior.prod_choose(word,b) for b,c in probe.items() if all(x>=y for x,y in zip(word,b)))
        if value:coords.append((i,value))
    return r,tuple(coords)

def induced_law(vertices,edges,weights):
    vertices=sorted(vertices);index={v:i for i,v in enumerate(vertices)}
    e=tuple((index[u],index[v]) for u,v in edges if u in index and v in index)
    return prior.graph_law(len(vertices),e,[weights[v] for v in vertices])

def full_tensor_pruning(n,edges,weights,k):
    start=perf_counter();left=defaultdict(int)
    law=prior.graph_law(n,edges,weights)
    for word,mult in law.items():
        for tensor,co in prior.cob_words(word,k).items():
            erased=[full_erasure(piece) for piece in tensor]
            if any(not e[1] for e in erased):continue
            lengths=tuple(map(len,tensor));powers=tuple(e[0] for e in erased)
            for coord in product(*(e[1] for e in erased)):
                coeff=mult*co
                for _,v in coord:coeff*=v
                left[lengths,powers,tuple(i for i,_ in coord)]+=coeff
    @lru_cache(None)
    def component_coords(vertices):
        e=induced_law(vertices,edges,[0]*n)
        return tuple((i,sum(c*probe.get(w,0) for w,c in e.items())) for i,probe in enumerate(critical_probes(len(vertices))) if any(probe.get(w,0) for w in e))
    right=defaultdict(int);histories=0
    for parts,cuts in prior.histories(frozenset(range(n)),edges,k):
        histories+=1
        powers=tuple(sum(weights[v] for v in p) for p in parts)
        poly={powers:1}
        for i,(a,b) in enumerate(cuts):
            j=next(j for j,p in enumerate(parts) if b in p)
            nxt=defaultdict(int)
            for power,c in poly.items():
                q=list(power);q[j]+=1;nxt[tuple(q)]+=c
                q=list(power);q[i]+=1;nxt[tuple(q)]-=c
            poly=clean(nxt)
        for coord in product(*(component_coords(p) for p in parts)):
            coeff=1
            for _,v in coord:coeff*=v
            for power,c in poly.items():right[tuple(map(len,parts)),power,tuple(i for i,_ in coord)]+=coeff*c
    l,r=clean(left),clean(right)
    assert l==r,(n,edges,weights,k,'full critical tensor mismatch')
    digest=hashlib.sha256(repr(sorted(l.items())).encode()).hexdigest()
    return {'n':n,'edges':edges,'weights':weights,'cut_depth':k,'histories':histories,'nonzero_full_tensor_coordinates':len(l),'coordinate_sha256':digest,'passed':True,'seconds':round(perf_counter()-start,3)}


def full_tensor_checks():
    start=perf_counter();cases=[]
    examples=[('path',5,[(0,1),(1,2),(2,3),(3,4)],[0,1,0,2,1]),('star',5,[(0,1),(0,2),(0,3),(0,4)],[1,0,2,1,0]),('spider_2_2_1',6,[(0,1),(1,2),(0,3),(3,4),(0,5)],[0,1,2,0,1,0])]
    for name,n,edges,weights in examples:
        for k in range(1,5):
            item=full_tensor_pruning(n,edges,weights,k);item['example']=name;cases.append(item)
    return {'scope':'Full critical Lie-dual tensor coordinates, including all ordered component lengths and all ghost/weight powers, for k=1,2,3,4 on an asymmetrically weighted path, star and spider. Independent direct iterated deconcatenation versus connected pruning histories.','cases':cases,'passed':True,'seconds':round(perf_counter()-start,3)}

@lru_cache(None)
def compositions(total,length):
    if length==0:return ((),) if total==0 else ()
    return tuple((first,)+tail for first in range(total+1) for tail in compositions(total-first,length-1))

@lru_cache(None)
def is_lyndon(word):
    return bool(word) and all(word<word[i:]+word[:i] for i in range(1,len(word)))

@lru_cache(None)
def lyndon_bracket(word):
    if len(word)==1:return {word:1}
    split=next(i for i in range(1,len(word)) if is_lyndon(word[i:]))
    u,v=word[:split],word[split:]
    assert is_lyndon(u)
    out=defaultdict(int)
    for a,c in lyndon_bracket(u).items():
        for b,d in lyndon_bracket(v).items():out[a+b]+=c*d;out[b+a]-=c*d
    return clean(out)

@lru_cache(None)
def all_lie_probes(n,m):
    return tuple(lyndon_bracket(w) for w in compositions(m,n) if is_lyndon(w))

def assert_zero_in_q(law,n,m):
    probes=all_lie_probes(n,m)
    for probe in probes:
        assert sum(c*probe.get(w,0) for w,c in law.items())==0,(n,m,'nonzero quotient pairing')
    return len(probes)

def lower_law(law):
    out=defaultdict(int)
    for w,c in law.items():
        for i,a in enumerate(w):
            if a:
                v=w[:i]+(a-1,)+w[i+1:];out[v]+=a*c
    return clean(out)

def lowering_and_leaf_checks(by):
    start=perf_counter();lower_cases=probe_evals=leaf_cases=leaf_probe_evals=0;by_order=[]
    for n,graphs in by.items():
        nlower=nleaf=0
        for edges in graphs:
            if n<=5:
                for weights in product(range(2),repeat=n):
                    lower_cases+=1;nlower+=1
                    law=prior.graph_law(n,edges,weights);left=lower_law(law)
                    weight_terms=defaultdict(int);edge_terms=defaultdict(int)
                    for v,a in enumerate(weights):
                        if a:
                            changed=list(weights);changed[v]-=1
                            for w,c in prior.graph_law(n,edges,changed).items():weight_terms[w]+=a*c
                    for j in range(len(edges)):
                        for w,c in prior.graph_law(n,edges[:j]+edges[j+1:],weights).items():edge_terms[w]+=c
                    right=defaultdict(int,weight_terms)
                    for w,c in edge_terms.items():right[w]+=c
                    assert left==clean(right),(n,edges,weights,'weighted lowering word identity')
                    if n+sum(weights)-2>=0:
                        residual=dict(left)
                        for w,c in weight_terms.items():residual[w]=residual.get(w,0)-c
                        probe_evals+=assert_zero_in_q(clean(residual),n,n+sum(weights)-2)
            if n<3:continue
            adj=adjacency(n,edges);leaves=[v for v in range(n) if len(adj[v])==1]
            law=prior.graph_law(n,edges,[0]*n)
            for t in range(1,n):
                leaf_cases+=1;nleaf+=1
                left=defaultdict(int)
                for w,c in law.items():
                    if all(a==0 for a in w[:t]):left[w[t:]]+=c
                right=defaultdict(int)
                for chosen in combinations(leaves,t):
                    chosen=set(chosen);remaining=set(range(n))-chosen
                    weights=[len(adj[v]&chosen) for v in range(n)]
                    for w,c in induced_law(remaining,edges,weights).items():right[w]+=factorial(t)*c
                residual=dict(left)
                for w,c in right.items():residual[w]=residual.get(w,0)-c
                leaf_probe_evals+=assert_zero_in_q(clean(residual),n-t,n-1)
        by_order.append({'n':n,'weighted_lowering_cases':nlower,'leaf_tower_layers':nleaf})
    return {'scope':'Weighted lowering: every free tree n<=5, all weights {0,1}, exact word identity including edge deletions, then full Lyndon-Lie quotient check. Leaf tower: every free tree 3<=n<=6 and every 1<=t<=n-1, checked against all Lyndon-Lie probes in the exact suffix bidegree.','weighted_lowering_cases':lower_cases,'lowering_quotient_probe_evaluations':probe_evals,'leaf_tower_layers':leaf_cases,'leaf_tower_probe_evaluations':leaf_probe_evals,'by_order':by_order,'passed':True,'seconds':round(perf_counter()-start,3)}


def run_checks(output_path=None):
    start=perf_counter();by=generate_free_trees(6)
    out={'free_tree_counts':[len(by[n]) for n in range(1,7)],'arithmetic':'Exact Python integers for polynomial and tensor checks; no numerical tolerance or randomized sampling.'}
    out['weighted_polynomials']=weighted_polynomial_checks(by)
    print('PASS exhaustive weighted S/AHU/core/centroid:',out['weighted_polynomials']['totals'],flush=True)
    out['lowering_and_leaf']=lowering_and_leaf_checks(by)
    print('PASS full-Lie lowering and leaf:',out['lowering_and_leaf']['weighted_lowering_cases'],'weighted cases;',out['lowering_and_leaf']['leaf_tower_layers'],'leaf layers',flush=True)
    out['full_tensor_pruning']=full_tensor_checks()
    print('PASS full critical tensor pruning:',len(out['full_tensor_pruning']['cases']),'cases',flush=True)
    out['seconds']=round(perf_counter()-start,3)
    out['all_passed']=True
    target=Path(output_path) if output_path is not None else (Path(__file__).resolve().parent/'output'/Path(__file__).with_suffix('.json').name)
    target.write_text(json.dumps(out,indent=2),encoding='utf8')
    return out

if __name__=='__main__':
    result=run_checks()
    print('All additional independent P3 checks passed in',result['seconds'],'seconds.')
