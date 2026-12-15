"""Exact check for a connected 8-regular pair on 26 vertices, Python >= 3.10.
Standard library only. The base graph has no terminal edges. Each lift is
checked on the entire base. The prefix identity for the remaining edges
then depends only on a subset of the five terminals.
"""
from itertools import permutations, combinations
from collections import defaultdict
from pathlib import Path
from math import factorial

def check(p, message):
    if not p: raise AssertionError(message)

def e(a,b):
    check(a!=b,'loop')
    return (a,b) if a<b else (b,a)

def act(edges,h):
    return frozenset(e(h[i],h[j]) for i,j in edges)

def even(p):
    return sum(p[i]>p[j] for i,j in combinations(range(len(p)),2))%2==0

T=tuple(range(5)); V=tuple(range(26))
rho=(1,0,2,3,4)
F=frozenset(e(i,(i+1)%5) for i in T)
orbit={act(F,h) for h in permutations(T) if even(h)}
check(len(orbit)==6 and act(F,rho) not in orbit,'C5 orbit')
X={a:i+5 for i,a in enumerate(combinations(T,2))}
Y={f:i+15 for i,f in enumerate(sorted(orbit,key=lambda f:sorted(f)))}
L=(21,22); R=(23,24,25)

def base():
    b=set()
    for ij,x in X.items():
        for i in ij:b.add(e(i,x))
        for jk,y in X.items():
            if set(ij).isdisjoint(jk):b.add(e(x,y))
        for f,y in Y.items():
            if ij in f:b.add(e(x,y))
    for a in L:
        for i in T+R:b.add(e(a,i))
    for a in R:
        for j in Y.values():b.add(e(a,j))
    return b

B=base(); G=B|F; H=B|act(F,rho)
def lift(h):
    p=list(V); p[:5]=h
    for (i,j),x in X.items():p[x]=X[e(h[i],h[j])]
    for f,y in Y.items():p[y]=Y[act(f,h)]
    return tuple(p)

def signature(g):
    """Compute an isomorphism invariant starting with only a set of edges."""
    adj=[set() for v in V]
    for u,v in g:adj[u].add(v);adj[v].add(u)
    check(len(g)==104 and all(len(r)==8 for r in adj),'size and regularity')
    group=defaultdict(list)
    for v in V:group[frozenset(adj[v])].append(v)
    groups=sorted((set(a) for a in group.values() if len(a)>1),key=len)
    check(list(map(len,groups))==[2,3],'twins')
    l,r=groups
    t=adj[min(l)]-r; y=adj[min(r)]-l; x=set(V)-t-y-l-r
    check((len(t),len(y),len(x))==(5,6,10),'recovered roles')
    cone={min(t)}
    while True:
        s=cone|set().union(*(adj[v] for v in cone))
        if s==cone:break
        cone=s
    check(len(cone)==26,'connected')
    links={v:tuple(sorted(adj[v]&t)) for v in x}
    check(set(links.values())==set(combinations(sorted(t),2)),'recovered incidences')
    collection={frozenset(links[w] for w in adj[v]&x) for v in y}
    inside=frozenset(a for a in g if set(a)<=t)
    return inside in collection

def code(g):
    s=''.join(str(int((i,j) in g)) for j in V for i in range(j))
    s+='0'*((-len(s))%6)
    return chr(len(V)+63)+''.join(chr(63+int(s[i:i+6],2)) for i in range(0,len(s),6))

def main():
    folder=Path(__file__).resolve().parent
    for name,g in [('R',G),('S',H)]:
        print(name,'connected, n=26, m=104, degree=8, terminal cycle in recovered family:',signature(g))
        file=folder/(name+'.g6')
        if file.exists():check(file.read_text(encoding='ascii').strip()==code(g),'graph6 mismatch')
        file=folder/(name+'.edges')
        if file.exists():
            rows=[tuple(map(int,s.split())) for s in file.read_text().splitlines()]
            check(len(rows)==104 and set(rows)==g,'edge file mismatch')
    check(signature(G)!=signature(H),'no obstruction')
    for h in permutations(T):
        if even(h):check(act(B,lift(h))==B,'A5 lift')
    images=set();count=0
    for i,j in combinations(T,2):
        h=list(rho);h[i],h[j]=h[j],h[i]; p=lift(h)
        check(sorted(p)==list(V) and act(B,p)==B,'bad map')
        a={i,j}; b={p[i],p[j]};images.add(frozenset(b))
        for k in range(6):
            for s0 in combinations(T,k):
                s=set(s0); dst={p[x] for x in s}
                allowed=s<=a or a<=s
                check(allowed==(dst<=b or b<=dst),'wrong prefix family')
                if not allowed:continue
                left=sum(set(pair)<=s for pair in F)
                right=sum(set(pair)<=dst for pair in act(F,rho))
                check(left==right,'terminal prefix mismatch')
                count+=1
    check(len(images)==10 and count==110,'coverage')
    print('All 60 even lifts and 110 legal terminal-prefix checks passed.')
    print('Orderings covered on each graph:',factorial(26))
    print('PASS. The regular graphs are nonisomorphic with equal full word counts.')

if __name__=='__main__':main()
