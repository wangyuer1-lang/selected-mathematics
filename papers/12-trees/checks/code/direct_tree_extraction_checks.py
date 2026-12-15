"""R6 direct word-to-connected-set extraction and singleton branch checks.

The word-side calculation uses only the enumerator, iterated word cuts,
critical Lie functionals and exact polynomial division. The graph-side
comparison enumerates connected subsets independently.
"""
from collections import defaultdict, Counter
from fractions import Fraction
from itertools import combinations
from math import factorial
from pathlib import Path
import json
import independent_p3_checks as wordops
import additional_p3_checks as graphops

def divide_z_minus_one(poly,k):
    p={j:Fraction(c) for j,c in poly.items() if c}
    for _ in range(k):
        q=defaultdict(Fraction)
        while p and max(p)>0:
            degree=max(p);c=p.pop(degree);q[degree-1]+=c
            p[degree-1]=p.get(degree-1,Fraction(0))+c
            if not p[degree-1]:p.pop(degree-1)
        assert not p,'nonzero remainder in center-star division'
        p={j:c for j,c in q.items() if c}
    return p

def extract(law,n,m):
    result=Counter({(n,0,m,()):1})
    for k in range(1,n):
        layers=defaultdict(lambda:defaultdict(Fraction))
        for word,mult in law.items():
            for tensor,sign in wordops.cob_words(word,k).items():
                coefficient=Fraction(mult*sign,factorial(k))
                core_power=None
                for i,piece in enumerate(tensor):
                    degree,value=wordops.erase(piece);coefficient*=value
                    if not coefficient:break
                    if i==k:core_power=degree
                if coefficient:
                    sizes=tuple(sorted(map(len,tensor[:-1])))
                    layers[len(tensor[-1]),sizes][core_power]+=coefficient
        for (h,sizes),poly in layers.items():
            for w,c in divide_z_minus_one(poly,k).items():
                assert c.denominator==1 and c>0
                result[h,k,w,sizes]+=int(c)
    return result

def join(R,n,a,b,A,B):
    edges=list(R);next_vertex=n
    for root,(branch_n,branch_edges,branch_root) in [(a,A),(b,B)]:
        mapping={branch_root:root}
        for v in range(branch_n):
            if v!=branch_root:mapping[v]=next_vertex;next_vertex+=1
        edges.extend((mapping[u],mapping[v]) for u,v in branch_edges)
    return graphops.adjacency(next_vertex,edges)

def main():
    by=graphops.generate_free_trees(6);cases=[]
    for n,trees in by.items():
        for edges in trees:
            weights_list=[[0]*n]
            if n<=5:weights_list += [[i%3 for i in range(n)],[(i+1)%3 for i in range(n)]]
            for weights in weights_list:
                law=wordops.graph_law(n,edges,weights)
                actual=extract(law,n,sum(weights));adj=graphops.adjacency(n,edges)
                expected=Counter((len(a),len(s),sum(weights[v] for v in a),s)
                                 for a,s in graphops.connected_rows(range(n),adj))
                assert actual==expected,(n,edges,weights)
                # The centroid case is read from the recovered polynomial alone.
                two=(n%2==0 and any(n//2 in sizes for h,k,w,sizes in actual))
                centroids=[r for r in range(n) if max(map(len,graphops.components(set(range(n))-{r},adj)),default=0)<=n/2]
                assert two==(len(centroids)==2)
                cases.append({'n':n,'edges':edges,'weights':weights,'terms':len(actual),'centroids':len(centroids)})
    rooted=[(1,(),0),(2,((0,1),),0),(3,((0,1),(1,2)),0),(3,((0,1),(1,2)),1)]
    compared=matched=singletons=0
    for n,trees in by.items():
        if n>5:continue
        for edges in trees:
            adj=graphops.adjacency(n,edges)
            for a,b in combinations(range(n),2):
                for A,B in combinations(rooted,2):
                    compared+=1
                    ab=join(edges,n,a,b,A,B);ba=join(edges,n,a,b,B,A)
                    if graphops.free_code(ab,[0]*len(ab))==graphops.free_code(ba,[0]*len(ba)):
                        matched+=1
                        assert graphops.rooted_code(adj,[0]*n,a)==graphops.rooted_code(adj,[0]*n,b)
                        singletons+=int(A[0]==1 or B[0]==1)
    report={'all_passed':True,'word_to_connected_set_cases':cases,
            'zero_weight_cases':sum(not any(c['weights']) for c in cases),
            'branch_interchanges_compared':compared,'isomorphic_interchanges':matched,
            'isomorphic_interchanges_with_singleton':singletons,
            'scope':'All free trees through order six with zero weights; two explicit extra weight vectors through order five. Branch-interchange hypotheses on every pair of vertices in every tree through order five with four distinct rooted attachments through order three.'}
    (Path(__file__).resolve().parent/'output/direct_tree_extraction_checks.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('PASS direct word-to-connected-set extraction:',len(cases),'cases')
    print('PASS branch interchange:',compared,'pairs;',matched,'isomorphic;',singletons,'with a singleton')
if __name__=='__main__':main()
