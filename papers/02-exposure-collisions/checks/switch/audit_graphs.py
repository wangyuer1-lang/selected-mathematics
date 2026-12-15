"""Independent optional check using NetworkX 3.6.1 and the supplied graph files.
No imports from the construction scripts. The dynamic-programming evaluations
are diagnostic only. The bijection and prefix certificates prove equality.
"""
import sys
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import factorial
import networkx as nx

def require(test,what):
    if not test:raise ValueError(what)

def get(name):
    folder=Path(__file__).resolve().parent
    g=nx.from_graph6_bytes((folder/(name+'.g6')).read_bytes().strip())
    edges=nx.read_edgelist(folder/(name+'.edges'),nodetype=int,data=False)
    require(nx.utils.graphs_equal(g,edges) or (set(g)==set(edges) and {frozenset(x) for x in g.edges}=={frozenset(x) for x in edges.edges}),'edge list mismatch')
    require(nx.is_connected(g),'disconnected graph')
    print(name,'n',len(g),'m',g.number_of_edges(),'degree counts',sorted(Counter(dict(g.degree).values()).items()))
    return g

def tables(g,points):
    n=len(g)
    # Last vertex recurrence, with arbitrary independent integer weights x[i,d].
    a=[sum(1<<v for v in g[u]) for u in range(n)]
    dp=[1]+[0]*((1<<n)-1)
    for s in range(1,1<<n):
        i=s.bit_count()
        rest=s
        while rest:
            bit=rest & -rest
            rest-=bit
            d=(s&a[bit.bit_length()-1]).bit_count()
            dp[s]+=points[i][d]*dp[s^bit]
    return dp[-1]

def cards(g,vertex):
    result=[]
    for obj in (g.nodes() if vertex else g.edges()):
        c=g.copy()
        if vertex:c.remove_node(obj)
        else:c.remove_edge(*obj)
        result.append(c)
    return result

if __name__=='__main__':
    print('Python',sys.version.split()[0],'NetworkX',nx.__version__)
    g,h=get('G'),get('H')
    r,s=get('R'),get('S')
    u,v=get('U'),get('V')
    require(nx.is_bipartite(u) and nx.is_bipartite(v),'not bipartite')
    for left,right in ((g,h),(r,s),(u,v)):
        require(not nx.vf2pp_is_isomorphic(left,right),'unexpected isomorphism')
        print('VF2++ nonisomorphism passed. Automorphism counts:',
              *(sum(1 for _ in nx.vf2pp_all_isomorphisms(q,q)) for q in (left,right)))
    for is_vertex in [True,False]:
        a=cards(g,is_vertex);b=cards(h,is_vertex)
        result=sum(any(nx.vf2pp_is_isomorphic(x,y) for y in b) for x in a)
        print('G cards having at least one H match:',result,'of',len(a),'vertex' if is_vertex else 'edge')
        require(result==(4 if is_vertex else 3),'unexpected deck statistic')
    for t in range(3):
        vals=[[1 if t==0 else 1+(13*i*i+29*d+17*i*d+5*t*d*d+t*i)%101
               for d in range(6)] for i in range(17)]
        a,b=tables(g,vals),tables(h,vals)
        require(a==b and (t or a==factorial(16)),'evaluation mismatch')
        print('Exact subset-DP specialization',t,a)
    print('PASS. Finite specializations alone do not certify equality of all coefficients.')
