"""Read-only audit of all five pairs and the first four stretches. Requires NetworkX >=3.2."""
import math
import platform
from itertools import permutations
import networkx as nx
from models import (T, FACES, PATHS, EXPECTED, ROOT, edge, chain, even, lift, mapped,
                    base, make, ensure, read_edges)

def width(g, order):
    b = g.copy()
    d = []
    for v in order:
        nbr = list(b[v])
        d.append(len(nbr))
        b.add_edges_from((a,c) for a in nbr for c in nbr if a<c)
        b.remove_node(v)
    ensure(len(b)==0, "incomplete order")
    return max(d)

def root_minor(b, ids):
    # Contract the face missing d into terminal d+1 cyclically.
    pieces = {i:{i} for i in T}
    for name,v in ids.items():
        if name[0]!="T":
            pieces[name[1]%4+1].add(v)
    for i in T:
        ensure(nx.is_connected(b.subgraph(pieces[i])), "disconnected branch set")
        for j in T:
            if i<j:
                ensure(any(b.has_edge(x,y) for x in pieces[i] for y in pieces[j]), "minor edge")
    return [sorted(pieces[i]) for i in T]

def word(E,o):
    return tuple(sum(edge(i,j) in E for j in o[:s]) for s,i in enumerate(o))

def audit_pair(label):
    E,ids,order = base(label)
    b = nx.Graph()
    b.add_edges_from(sorted(E))
    branch = root_minor(b,ids)
    even_group = {p for p in permutations(T) if even(p)}
    actual=set()
    for iso in nx.isomorphism.GraphMatcher(b,b).isomorphisms_iter():
        if {iso[i] for i in T}==set(T):
            actual.add(tuple(iso[i] for i in T))
    ensure(actual==even_group,"terminal automorphism group")
    for p in even_group:
        h=lift(ids,p)
        ensure(set(h)==set(h.values()) and mapped(E,h)==E, "lift")
    graphs=[]
    for side in PATHS:
        D=read_edges(ROOT/"data"/f"{label}_{side}.edges")
        expected,elim = make(label,side)
        ensure(D==expected and order==elim,"data do not match construction")
        g=nx.Graph()
        g.add_edges_from(sorted(D))
        ensure(nx.is_connected(g) and nx.check_planarity(g)[0],"connected, planar")
        stats=(len(g),g.number_of_edges(),max(dict(g.degree).values()),
               len(nx.cycle_basis(g)),nx.girth(g),nx.node_connectivity(g))
        ensure(stats==EXPECTED[label],str(stats))
        ensure(width(g,order)==3,"elimination upper bound")
        graphs.append(g)
    ensure(not nx.vf2pp_is_isomorphic(*graphs),"isomorphic pair")
    print(f"{label}   n,m,Delta,beta,girth,kappa = {stats}.  Planar, nonisomorphic.  tw = 3.")
    print("    K4 branch sets:",branch)
    print("    elimination order:",order)
    print("    verified all even lifts. Number of orders per graph:",math.factorial(len(b)))
    if label=="E":
        cores=[nx.k_core(g,2) for g in graphs]
        ensure(all(len(c)==40 for c in cores) and nx.vf2pp_is_isomorphic(*cores),"E 2-cores")
        print("    the 40-vertex 2-cores are isomorphic.")

def check_switch():
    F,J=[chain(path) for path in PATHS.values()]
    reached=set()
    print("Terminal orders (input -> output, then the common contribution of the three extra edges)")
    for order in permutations(T):
        i,j=order[:2]
        p=[2,1,3,4]
        p[i-1],p[j-1]=p[j-1],p[i-1]
        ensure(even(p),"odd permutation")
        h=dict(zip(T,p))
        dest=tuple(h[k] for k in order)
        ensure(word(F,order)==word(J,dest),"word mismatch")
        reached.add(dest)
        print("".join(map(str,order)),"->","".join(map(str,dest)),word(F,order))
    ensure(len(reached)==24,"not bijective")
    ensure(all(mapped(F,dict(zip(T,p)))!=J for p in permutations(T) if even(p)),
           "terminal path is in the same orbit")

def audit_stretch(label,k):
    # Compress chains in the base only. A length 2k chain retains one original
    # degree-two vertex. The terminal paths have already been removed.
    recovered=[]
    for side in PATHS:
        E,order=make(label,side,k)
        G=nx.Graph()
        G.add_edges_from(sorted(E))
        n,m,girth=(48*k-16,48*k+3,3*k+1) if label=="A" else (60*k-16,60*k+3,5*k)
        ensure((len(G),G.number_of_edges(),nx.girth(G))==(n,m,girth),"stretch counts")
        ensure(nx.check_planarity(G)[0] and width(G,order)==3,"stretch width/planarity")
        ensure({i for i,d in G.degree() if d>=4}==set(T),"terminal recognition")
        G.remove_edges_from(chain(PATHS[side]))
        H=nx.Graph()
        for i,d in G.degree():
            if d==2:
                continue
            for j in G[i]:
                last,v,length=i,j,1
                while G.degree(v)==2:
                    last,v=v,next(t for t in G[v] if t!=last)
                    length+=1
                if i>v:
                    continue
                ensure(length in (k,2*k) and i!=v,"unexpected chain")
                if length==k:
                    H.add_edge(i,v)
                else:
                    nx.add_path(H,[i,edge(i,v),v])
        H.add_edges_from(chain(PATHS[side]))
        original=nx.Graph()
        original.add_edges_from(sorted(make(label,side)[0]))
        ensure(nx.vf2pp_is_isomorphic(H,original),"chain restoration")
        recovered.append(H)
    ensure(not nx.vf2pp_is_isomorphic(*recovered),"compressed pair")
    print(f"Stretch {label}, length {k}: n={n}, m={m}, girth={girth}. Checked via chain compression.")

if __name__=="__main__":
    print("Python",platform.python_version(),"NetworkX",nx.__version__)
    check_switch()
    for family in EXPECTED:
        audit_pair(family)
    for family in ("A","D"):
        for length in range(1,5):
            audit_stretch(family,length)
    print("PASS. Finite checks only. The proof for all orderings is the bijection.")
