"""Exact certificate for the two 16-vertex graphs. Python >=3.10, standard library.
Run python verify.py in any directory. No randomization or numerical hashing.
The labels in this script are zero-based. The graph6 data and edge lists are
read from the directory containing this file, if present.
"""
from itertools import permutations, combinations
from collections import Counter
from math import factorial
from pathlib import Path

def check(ok, message):
    if not ok: raise AssertionError(message)

N = 16
V = tuple(range(N))
T = (0,1,2,3)
MATCHES = (((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2)))
RHO = (1,0,2,3)

def edge(a,b):
    check(a!=b, 'loop')
    return (a,b) if a<b else (b,a)

X = {e:4+2*i+j for i,m in enumerate(MATCHES) for j,e in enumerate(m)}
def C(i): return 10+i%3
def D(i): return 13+i%3

def base():
    b=set()
    for i,m in enumerate(MATCHES):
        for u,v in m:
            x=X[(u,v)]
            for a in (u,v,C(i),D(i)): b.add(edge(x,a))
        b.add(edge(C(i),C(i+1)))
        b.add(edge(C(i),D(i+1)))
    return b

def image(g,p):
    return {edge(p[u],p[v]) for u,v in g}

B=base()
F={(0,1),(1,2),(2,3)}
G=B|F
H=B|image(F,RHO)

def code(g):
    bits=''.join(str(int((u,v) in g)) for v in V for u in range(v))
    return chr(N+63)+''.join(chr(63+int(bits[j:j+6],2)) for j in range(0,len(bits),6))

def adj(g):
    a=[set() for _ in V]
    for u,v in g:a[u].add(v);a[v].add(u)
    return a

def profile(g):
    """Recognize the four roles and the directed matching cycle without using labels."""
    a=adj(g)
    r={0}
    while True:
        tmp=r|set().union(*(a[u] for u in r))
        if tmp==r:break
        r=tmp
    check(len(r)==N and len(g)==33,'order, size or connectivity')
    d={v for v in V if len(a[v])==3}
    t={v for v in V if v not in d and not a[v]&d}
    c={v for v in V if a[v]&d and len(a[v])==5}
    x={v for v in V if a[v]&d and len(a[v])==4}
    check((len(t),len(x),len(c),len(d))==(4,6,3,3),'role partition')
    pairs={v:tuple(sorted(a[v]&t)) for v in x}
    check(set(pairs.values())==set(combinations(sorted(t),2)), 'pair vertices')
    by_x={frozenset(a[v]&x):v for v in c}
    check(len(by_x)==3 and all(len(k)==2 for k in by_x),'matchings')
    nxt={};count={}
    for u in c:
        nb=a[u]&d
        check(len(nb)==1,'directed successor')
        nxt[u]=by_x[frozenset(a[next(iter(nb))]&x)]
        count[u]=sum(pairs[v] in g for v in a[u]&x)
    check(all(nxt[u]!=u and nxt[nxt[nxt[u]]]==u for u in c),'directed 3-cycle')
    check(sorted(count.values())==[0,1,2],'matching edge counts')
    u=max(c,key=count.get)
    return count[u],count[nxt[u]],count[nxt[nxt[u]]]

def lift(h):
    p=list(h)+[None]*(N-4)
    for (i,j),x in X.items():p[x]=X[edge(h[i],h[j])]
    for k,m in enumerate(MATCHES):
        target=tuple(sorted(image(m,h)))
        j=MATCHES.index(target)
        p[C(k)]=C(j);p[D(k)]=D(j)
    return tuple(p)

def tables(g):
    """Compute all induced edge counts independently for this input graph."""
    nb=[sum(1<<i for i in a) for a in adj(g)]
    f=[0]*(1<<N)
    for s in range(1,1<<N):
        lo=s&-s;rest=s^lo
        f[s]=f[rest]+(nb[lo.bit_length()-1]&rest).bit_count()
    return f

def verify_prefixes():
    """Every member of every ordering class is certified via all its legal prefixes."""
    left,right=tables(G),tables(H)
    target_pairs=set()
    masks_checked=orders=0
    for u,v in combinations(T,2):
        h=list(RHO)
        h[u],h[v]=h[v],h[u]
        p=lift(h)
        check(sorted(p)==list(V) and image(B,p)==B,'invalid lift')
        q=edge(p[u],p[v])
        target_pairs.add(q)
        U=(1<<u)|(1<<v);Q=(1<<q[0])|(1<<q[1])
        ss=[0]*(1<<N)
        count=0
        for s in range(1<<N):
            lo=s&-s
            if lo:ss[s]=ss[s^lo]|(1<<p[lo.bit_length()-1])
            src=s&15; dst=ss[s]&15
            allowed=src&U in (src,U)
            check(allowed==(dst&Q in (dst,Q)),'prefix class not mapped bijectively')
            if allowed:
                check(left[s]==right[ss[s]],'different number of induced edges')
                count+=1
        check(count==7*(1<<(N-4)),'wrong prefix count')
        masks_checked+=count;orders+=factorial(N)//6
        print('  pair',str((u,v)),'->',str(q),' lift',p,' prefixes',count)
    check(len(target_pairs)==6 and orders==factorial(N),'class coverage')
    print('Legal prefix comparisons:',masks_checked)
    print('Orderings covered on each graph:',orders)

def main():
    folder=Path(__file__).resolve().parent
    for name,g in [('G',G),('H',H)]:
        print(name,code(g),'degrees',sorted(Counter(map(len,adj(g))).items()),'signature',profile(g))
        file=folder/(name+'.g6')
        if file.exists():check(file.read_text(encoding='ascii').strip()==code(g),'graph6 mismatch')
        file=folder/(name+'.edges')
        if file.exists():
            rows=[tuple(map(int,s.split())) for s in file.read_text().splitlines()]
            check(len(rows)==33 and set(rows)==g,'edge file mismatch')
    check(profile(G)!=profile(H),'isomorphism obstruction failed')
    lifts=[h for h in permutations(T) if image(B,lift(h))==B]
    even=[h for h in permutations(T) if sum(h[u]>h[v] for u,v in combinations(T,2))%2==0]
    check(lifts==even,'A4 action')
    print('Base lifts agree exactly with the twelve even permutations.')
    verify_prefixes()
    print('PASS. The graphs are nonisomorphic and the full word counts are identical.')

if __name__=='__main__':main()
