"""Reproduce U's finite checks with exact word operations, standard library.

Output is adjacent to this script. The critical section is reconstructed from
the Lie pairing in independent_p3_checks.py, not from a list of graph laws.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import permutations, product, combinations
from math import factorial, comb
from pathlib import Path
import importlib.util
import json
import time

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('p3_checks', HERE / 'independent_p3_checks.py')
p3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p3)

def clean(d):
    return {k:v for k,v in d.items() if v}

@lru_cache(None)
def orders(n):
    return tuple(permutations(range(n)))

def adjacency(n, edges):
    out=[0]*n
    for a,b in edges:
        out[a]|=1<<b
        out[b]|=1<<a
    return out

def canonical(n, edges):
    adj=adjacency(n, edges)
    degrees=[a.bit_count() for a in adj]
    blocks=[tuple(v for v in range(n) if degrees[v]==d) for d in sorted(set(degrees))]
    best=None
    for block_orders in product(*(permutations(block) for block in blocks)):
        ordering=sum(block_orders, ())
        pos={v:i for i,v in enumerate(ordering)}
        candidate=tuple(sorted(tuple(sorted((pos[a],pos[b]))) for a,b in edges))
        if best is None or candidate<best:
            best=candidate
    return best

@lru_cache(None)
def free_trees(n):
    if n==1:
        return ((),)
    return tuple(sorted({canonical(n, e+((v,n-1),))
                         for e in free_trees(n-1) for v in range(n-1)}))

@lru_cache(None)
def unicyclic(n):
    return tuple(sorted({canonical(n, tuple(sorted(e+(pair,))))
                         for e in free_trees(n)
                         for pair in combinations(range(n),2) if pair not in e}))

def split_components(n, edges):
    adj=adjacency(n,edges)
    unseen=set(range(n)); result=[]
    while unseen:
        stack=[min(unseen)]; unseen.remove(stack[0]); component=[]
        while stack:
            v=stack.pop();component.append(v)
            near=[w for w in unseen if adj[v]>>w&1]
            unseen.difference_update(near);stack.extend(near)
        result.append(tuple(sorted(component)))
    return result

def induced(n, edges, vertices):
    pos={v:i for i,v in enumerate(vertices)}
    return tuple(sorted((min(pos[a],pos[b]),max(pos[a],pos[b]))
                        for a,b in edges if a in pos and b in pos))

def cycle_data(n,edges):
    adj=[set() for _ in range(n)]
    for a,b in edges:adj[a].add(b);adj[b].add(a)
    leaves=[v for v in range(n) if len(adj[v])==1]
    removed=set()
    while leaves:
        v=leaves.pop()
        if v in removed:continue
        removed.add(v)
        for w in list(adj[v]):
            adj[w].remove(v)
            if len(adj[w])==1:leaves.append(w)
        adj[v].clear()
    vertices=tuple(v for v in range(n) if v not in removed)
    cyc=tuple(e for e in edges if e[0] in vertices and e[1] in vertices)
    bridges=tuple(e for e in edges if e not in cyc)
    return vertices,cyc,bridges

@lru_cache(None)
def law(n, edges, weights=()):
    adj=adjacency(n,edges);out=Counter()
    if not weights:weights=(0,)*n
    for ordering in orders(n):
        seen=0;w=[]
        for vertex in ordering:
            w.append((adj[vertex]&seen).bit_count()+weights[vertex])
            seen|=1<<vertex
        out[tuple(w)]+=1
    return dict(out)

@lru_cache(None)
def cut(n,edges,marks):
    adj=adjacency(n,edges);out=Counter()
    marks=set(marks)
    for ordering in orders(n):
        seen=0;w=[];last=-1
        for i,vertex in enumerate(ordering):
            w.append((adj[vertex]&seen).bit_count())
            seen|=1<<vertex
            if vertex in marks:last=i
        word=tuple(w)
        for k in range(last+1,n+1):out[word[:k],word[k:]]+=1
    return dict(out)

@lru_cache(None)
def shuffle(a,b):
    if not a:return {b:1}
    if not b:return {a:1}
    out=Counter()
    for w,c in shuffle(a[1:],b).items():out[(a[0],)+w]+=c
    for w,c in shuffle(a,b[1:]).items():out[(b[0],)+w]+=c
    return dict(out)

def shuffle_laws(a,b):
    out=defaultdict(Fraction)
    for w,c in a.items():
        for v,d in b.items():
            for z,m in shuffle(w,v).items():out[z]+=c*d*m
    return clean(out)

def double_product(a,b):
    out=Counter()
    for (u,v),c in a.items():
        for (x,y),d in b.items():
            for l,lc in shuffle(u,x).items():
                for r,rc in shuffle(v,y).items():out[l,r]+=c*d*lc*rc
    return dict(out)

def branch_product(n,edges,root):
    remaining=tuple(v for v in range(n) if v!=root)
    re=induced(n,edges,remaining)
    neighbours={b if a==root else a for a,b in edges if root in (a,b)}
    out={((),()):1}
    for c in split_components(n-1,re):
        ce=induced(n-1,re,c)
        marked=tuple(i for i,v in enumerate(c) if remaining[v] in neighbours)
        out=double_product(out,cut(len(c),ce,marked))
    return out

def branch_extract(n,edges,root):
    rooted=cut(n,edges,(root,))
    layers=[Counter() for _ in range(n+1)]
    for (a,b),c in rooted.items():layers[len(a)][a+b]+=c
    degree=sum(root in e for e in edges)
    out=Counter()
    for k in range(1,n+1):
        for word in layers[k].keys()|layers[k-1].keys():
            coefficient=layers[k][word]-layers[k-1][word]
            if coefficient and word[k-1]==degree:
                out[word[:k-1],word[k:]]+=coefficient
    return clean(out)

@lru_cache(None)
def section_basis(n):
    ts=sorted(p3.trees(n),key=p3.signature)
    words=tuple(p3.word(t) for t in ts)
    lies=tuple(p3.lie(t) for t in ts)
    matrix=tuple(tuple(l.get(w,0) for l in lies) for w in words)
    for i,row in enumerate(matrix):
        assert row[i]==1 and not any(row[i+1:])
    return words,lies,matrix

@lru_cache(None)
def sigma(word):
    n=len(word)
    if not n or sum(word)!=n-1:return {}
    ws,lies,matrix=section_basis(n)
    coeff=[l.get(word,0) for l in lies]
    for i in range(len(coeff)-1,-1,-1):
        c=coeff[i]
        if c:
            for j in range(i):coeff[j]-=c*matrix[i][j]
    return {w:c for w,c in zip(ws,coeff) if c}

@lru_cache(None)
def forest_projection(word):
    if not word:return {():Fraction(1)}
    defect=len(word)-sum(word)
    if defect<=0:return {}
    out=defaultdict(Fraction)
    for k in range(1,len(word)+1):
        first=sigma(word[:k])
        if not first:continue
        rest=forest_projection(word[k:])
        for w,c in shuffle_laws(first,rest).items():out[w]+=c/defect
    return clean(out)

@lru_cache(None)
def scalar_forest(word):
    if not word:return {():Fraction(1)}
    defect=len(word)-sum(word)
    if defect<=0:return {}
    out=defaultdict(Fraction)
    for k in range(1,len(word)+1):
        if sum(word[:k])!=k-1:continue
        c=p3.epsilon(k).get(word[:k],0)
        if not c:continue
        for part,d in scalar_forest(word[k:]).items():
            out[tuple(sorted((k,)+part))]+=c*d/defect
    return clean(out)

def project(law_value,marked=False,complement=False):
    out=defaultdict(Fraction)
    for key,c in law_value.items():
        prefix=key[0] if marked else key
        if complement:out[key]+=c
        sign=-1 if complement else 1
        for word,d in forest_projection(prefix).items():
            target=(word,key[1]) if marked else word
            out[target]+=sign*c*d
    return clean(out)

@lru_cache(None)
def lower_word(word,k):
    if k<0 or k>sum(word):return {}
    if k==0:return {word:1}
    if not word:return {}
    out={}
    for j in range(min(word[0],k)+1):
        for tail,c in lower_word(word[1:],k-j).items():
            out[(word[0]-j,)+tail]=comb(word[0],j)*c
    return out

def lower_law(value,k,marked=False):
    out=defaultdict(Fraction)
    for key,c in value.items():
        word=key[0]+key[1] if marked else key
        left=len(key[0]) if marked else None
        for v,d in lower_word(word,k).items():
            target=(v[:left],v[left:]) if marked else v
            out[target]+=c*d
    return clean(out)

def first_stage(value,edges_count,marked=False):
    return [project(lower_law(value,j,marked),marked,True)
            for j in range(edges_count+1)]

def classify(stage,edges_count,marked=False,scalar=False):
    out=defaultdict(Fraction)
    for j,value in enumerate(stage):
        if not value:continue
        for k in range(edges_count-j+1):
            lowered=lower_law(value,k,marked)
            if scalar:
                contracted=defaultdict(Fraction)
                for word,c in lowered.items():
                    for part,d in scalar_forest(word).items():contracted[part]+=c*d
                lowered=clean(contracted)
            for d in range(j+1):
                factor=comb(j,d)*(-1)**(j-d)
                c=j+k-d
                for key,value2 in lowered.items():out[c,d,key]+=factor*value2
    return clean(out)

def direct_classified(n,edges,cycle,marks=None,scalar=False):
    cyc=set(cycle);out=Counter();m=len(edges)
    for mask in range(1<<m):
        removed=tuple(e for j,e in enumerate(edges) if mask>>j&1)
        remaining=tuple(e for j,e in enumerate(edges) if not(mask>>j&1))
        c=sum(e in cyc for e in removed);d=len(removed)-c
        if scalar:
            components=split_components(n,remaining)
            if len(remaining)!=n-len(components):continue
            out[c,d,tuple(sorted(map(len,components)))]+=1
        else:
            direct=cut(n,remaining,marks) if marks is not None else law(n,remaining)
            for key,value in direct.items():out[c,d,key]+=value
    return dict(out)

def check_U_recovery(n,edges,cycle,classified):
    g=len(cycle);b=n-g
    forest=Counter();cyclic=Counter();U=Counter()
    for (deleted_c,deleted_b,part),value in classified.items():
        assert value.denominator==1
        forest[part]+=int(value)
        if g-deleted_c==g-1:cyclic[part]+=int(value)
    assert all(value%g==0 for value in cyclic.values())
    for part,value in forest.items():U[part,0]=value
    for part,value in cyclic.items():U[part,1]=value//g
    expected=Counter()
    for mask in range(1<<len(edges)):
        retained=tuple(e for j,e in enumerate(edges) if mask>>j&1)
        part=tuple(sorted(map(len,split_components(n,retained))))
        expected[part,len(retained)-n+len(part)]+=1
    assert U==expected

def main():
    started=time.time()
    counts={n:len(unicyclic(n)) for n in range(3,8)}
    assert list(counts.values())==[1,2,5,13,33],counts
    result={'catalogue_counts':counts,'checks':{},'method':
            'Critical sigma reconstructed from the exact plane-tree Lie pairing. '
            'Pi_f and rho_x computed on words by convolution, using rational coefficients. '
            'Exponentials use independent binomial lowering of letters. '
            'Compared with direct vertex-order or edge-subset enumerations.'}
    checks=result['checks']
    pairs=0
    for n in range(2,7):
        for edges in free_trees(n):
            adj=adjacency(n,edges)
            for marks in combinations(range(n),2):
                rest=tuple(v for v in range(n) if v not in marks)
                le=induced(n,edges,marks);re=induced(n,edges,rest)
                mask=sum(1<<v for v in marks)
                weights=tuple((adj[v]&mask).bit_count() for v in rest)
                expected={(a,b):c*d for a,c in law(2,le).items()
                          for b,d in law(n-2,re,weights).items()}
                actual={key:c for key,c in cut(n,edges,marks).items() if len(key[0])==2}
                assert actual==expected,(n,edges,marks)
                pairs+=1
    assert pairs==136
    checks['two_marked_first_cut']={'instances':pairs,'orders':'2..6','passed':True}
    print('PASS first-cut: 136 marked pairs',flush=True)

    roots=unique=0
    for n in range(3,7):
        for edges in unicyclic(n):
            for root in range(n):
                assert branch_extract(n,edges,root)==branch_product(n,edges,root)
                roots+=1
            degrees=[a.bit_count() for a in adjacency(n,edges)]
            d=max(degrees)
            if degrees.count(d)==1:
                extracted=Counter()
                for word,c in law(n,edges).items():
                    for i,a in enumerate(word):
                        if a==d:extracted[word[:i],word[i+1:]]+=c
                assert dict(extracted)==branch_product(n,edges,degrees.index(d))
                unique+=1
    assert roots==114 and unique==11
    checks['root_branch_product']={'instances':roots,'orders':'3..6','passed':True}
    checks['unique_maximum']={'instances':unique,'orders':'3..6','passed':True}
    print('PASS branch extraction: 114 roots; unique maximum: 11 graphs',flush=True)

    graphs=erasure=intermediate=0
    per_graph=[]
    for n in range(3,8):
        for index,edges in enumerate(unicyclic(n)):
            before=time.time()
            marks,cyc,bridges=cycle_data(n,edges)
            g=len(cyc)
            E=law(n,edges)
            # Extract original cycle marks from ordinary deconcatenation.
            coproduct=Counter()
            for word,c in E.items():
                for k in range(n+1):coproduct[word[:k],word[k:]]+=c
            K=project(coproduct,marked=True,complement=True)
            assert K==cut(n,edges,marks),(n,index,'original cycle marks')
            ordinary_stage=first_stage(E,n)
            classified=classify(ordinary_stage,n,scalar=True)
            direct=direct_classified(n,edges,cyc,scalar=True)
            assert classified==direct,(n,index,'classified forests')
            check_U_recovery(n,edges,cyc,classified)
            graphs+=1

            marked_stage=first_stage(K,n,marked=True)
            erased=defaultdict(Fraction)
            for j in range(g+1):
                for key,value in lower_law(marked_stage[j],g-j,True).items():
                    erased[key]+=(-1)**j*value
            erased=clean(erased)
            assert erased==cut(n,bridges,marks),(n,index,'complete cycle erasure')
            erasure+=1
            if n<=6:
                psi=classify(marked_stage,n,marked=True)
                expected=direct_classified(n,edges,cyc,marks=marks)
                assert psi==expected,(n,index,'all intermediate marked coefficients')
                intermediate+=1
            elapsed=round(time.time()-before,3)
            per_graph.append({'n':n,'index':index,'edges':edges,'cycle_vertices':marks,
                              'word_support':len(E),'cycle_law_support':len(K),
                              'full_marked_layers':n<=6,'seconds':elapsed})
            print(f'PASS n={n} graph={index+1}/{len(unicyclic(n))} '
                  f'cycle={g} word/extraction checks ({elapsed}s)',flush=True)
    assert graphs==54 and erasure==54 and intermediate==21
    checks['cycle_mark_extraction']={'instances':graphs,'orders':'3..7','passed':True}
    checks['classified_forests_and_U']={'instances':graphs,'orders':'3..7','passed':True}
    checks['complete_original_cycle_erasure']={'instances':erasure,'orders':'3..7','passed':True}
    checks['all_intermediate_marked_deletion_layers']={'instances':intermediate,'orders':'3..6','passed':True}
    result['graphs']=per_graph
    result['seconds']=round(time.time()-started,3)
    result['scope_limitations']=['No claim of completeness inferred from finite checks.',
        'At order seven only complete cycle erasure is tested for the marked classified law; '
        'the full marked intermediate law is checked through order six.',
        'The twelve-vertex strictness pair and three-mark example are checked separately '
        'in unicyclic_examples.py.']
    (HERE/'output/unicyclic_checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('PASS all U section 8 catalogue checks',checks,flush=True)

if __name__=='__main__':
    main()
