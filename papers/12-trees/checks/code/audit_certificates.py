"""Round-0 stop-condition certificates, using only the Python standard library.

This is NOT the full manuscript reproduction suite: other checks are run by run_all.py.
The specialization certificate is independently recomputed by permutation
enumeration and subset dynamic programming, without using the search output.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, product
from math import factorial
from pathlib import Path
import csv,json,hashlib

BASE=Path(__file__).resolve().parent
OUT=BASE/'output'

# All graphs have vertex set {0,...,5}. G1=2K3 and G2=C6.
GRAPHS=[
 [(0,1),(0,2),(1,2),(3,4),(3,5),(4,5)],
 [(0,1),(0,2),(1,3),(2,4),(3,5),(4,5)],
 [(0,1),(1,2),(2,5),(3,4),(3,5),(4,5)],
 [(0,2),(1,4),(2,5),(3,4),(3,5),(4,5)],
 [(0,3),(1,4),(2,5),(3,4),(3,5),(4,5)],
]
COEFF=[-1,-1,6,-6,2]

def exposure_brute(edges):
    adj=[set() for _ in range(6)]
    for u,v in edges:adj[u].add(v);adj[v].add(u)
    law=Counter()
    for order in permutations(range(6)):
        seen=set();word=[]
        for v in order:word.append(len(adj[v]&seen));seen.add(v)
        law[tuple(word)]+=1
    return law

def exposure_dp(edges):
    adj=[0]*6
    for u,v in edges:adj[u]|=1<<v;adj[v]|=1<<u
    @lru_cache(None)
    def dp(mask):
        if not mask:return {():1}
        out=defaultdict(int)
        for v in range(6):
            if mask&(1<<v):
                rest=mask^(1<<v);letter=(adj[v]&rest).bit_count()
                for word,c in dp(rest).items():out[word+(letter,)]+=c
        return dict(out)
    return dp(63)

def proper_count(edges,q):
    return sum(all(c[u]!=c[v] for u,v in edges) for c in product(range(q),repeat=6))

def u_certificate(edges,cycle):
    u,typed=Counter(),Counter()
    for mask in range(1<<len(edges)):
        parent=list(range(12))
        def find(v):
            while parent[v]!=v:
                parent[v]=parent[parent[v]];v=parent[v]
            return v
        kept=[]
        for j,(v,w) in enumerate(edges):
            if mask>>j&1:parent[find(v)]=find(w);kept.append((v,w))
        part=tuple(sorted(Counter(find(v) for v in range(12)).values()))
        nullity=len(kept)-12+len(part)
        u[part,nullity]+=1
        if nullity==0:
            c=sum(e in cycle for e in kept);typed[part,c,len(kept)-c]+=1
    return u,typed

def main():
    OUT.mkdir(exist_ok=True);reports=[];mapping=[]
    laws=[exposure_brute(e) for e in GRAPHS]
    assert all(sum(a.values())==factorial(6) for a in laws)
    assert all(a==exposure_dp(e) for a,e in zip(laws,GRAPHS))
    words=sorted(set().union(*(set(a) for a in laws)))
    residual={w:sum(c*a.get(w,0) for c,a in zip(COEFF,laws)) for w in words}
    assert all(v==0 for v in residual.values())
    colors={q:[proper_count(e,q) for e in GRAPHS] for q in [2,3,4]}
    assert colors[2]==[0,2,0,0,0]
    cres={q:sum(c*v for c,v in zip(COEFF,values)) for q,values in colors.items()}
    assert cres[2]==-2
    with (OUT/'specialization_word_certificate.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['word','G1','G2','G3','G4','G5','linear_residual'])
        for word in words:w.writerow([' '.join(map(str,word)),*(a.get(word,0) for a in laws),residual[word]])
    certificate={'vertices':6,'coefficients':COEFF,'graphs':GRAPHS,'word_support_union':len(words),'enumerator_coefficient_sums':[sum(a.values()) for a in laws],'E_residual_nonzero_terms':0,'brute_dp_agree':True,'proper_color_counts':colors,'chromatic_residual':cres,'interpretation':'No universal Q-linear map L with L(E_G)=X_G, or L(E_G)=chromatic_polynomial(G), for all finite simple graphs. This does NOT exhibit a pair with equal E and unequal X.'}
    (OUT/'specialization_certificate.json').write_text(json.dumps(certificate,indent=2),encoding='utf-8')
    reports.append(f'PASS independent specialization obstruction: {len(words)} word coordinates, E residual 0; chromatic residual at q=2 is -2.')
    mapping.append(['review/OPEN_ISSUES.md I01','Five-graph relation, linear specialization impossible','code/run_all.py','E residual 0; chromatic residual -2','0; -2','YES'])

    # [0,1] shuffle [0]: direct positional insertion, including multiplicity.
    sh=Counter((0,1)[:i]+(0,)+(0,1)[i:] for i in range(3))
    assert sh=={(0,0,1):2,(0,1,0):1}
    assert (0,0,1)<(0,1,0)
    reports.append('PASS P1 lexicographic counterexample: [0,1] shuffle [0] = 2[0,0,1]+[0,1,0]; correction term is smaller.')
    mapping.append(['review/OPEN_ISSUES.md I02','P1 first-zero proof direction','code/run_all.py','001 coefficient 2, 010 coefficient 1','2; 1','YES'])

    g=[(0,1),(1,2),(2,3),(1,4),(0,5),(0,6),(6,7),(6,8),(8,9),(9,10),(0,11),(8,11)]
    h=[(0,1),(1,2),(2,3),(1,4),(0,5),(5,6),(6,7),(5,8),(5,9),(9,10),(0,11),(9,11)]
    ug,fg=u_certificate(g,{(0,6),(6,8),(0,11),(8,11)})
    uh,fh=u_certificate(h,{(0,5),(5,9),(0,11),(9,11)})
    assert ug==uh and len(ug)==115 and sum(ug.values())==4096
    assert fg[(1,2,3,6),0,8]==1 and fh[(1,2,3,6),0,8]==0
    assert fh[(1,2,4,5),0,8]==1
    with (OUT/'U_strictness_115_coefficients.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['component_sizes','nullity','G_coefficient','H_coefficient'])
        for (part,j),c in sorted(ug.items()):w.writerow([' '.join(map(str,part)),j,c,uh[part,j]])
    reports.append('PASS U Appendix A: 4096 subsets per graph; 115 equal U coefficients; typed forest witness 1 versus 0.')
    mapping.append(['U Proposition 7.5 and Appendix A','Equal U; distinct classified forest coefficient','code/run_all.py','4096; 115; 1 versus 0','4096; 115; 1 versus 0','YES'])

    with (BASE/'claims_map.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f);w.writerow(['Manuscript location','Claim','Script','Expected','Observed','Match']);w.writerows(mapping)
    log='\n'.join(reports)+'\nScope: audit certificates; the complete suite is run_all.py.\n'
    (OUT/'run_all.txt').write_text(log,encoding='utf-8')
    print(log)
if __name__=='__main__':main()
