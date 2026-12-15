"""Exact finite checks for ACR-T01.  Python 3.10+ standard library.
The theorem on four trees does not depend on any run of this program.
Use --emit in a copy without the two CSV files to create them.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,permutations,product
from pathlib import Path
from math import factorial
import csv,io,platform,sys
assert __debug__
HERE=Path(__file__).resolve().parent
P=10007
assert all(P%d for d in range(2,101))
def table(name,rows):
    s=io.StringIO()
    csv.writer(s,lineterminator='\n').writerows(rows)
    f=HERE/name
    if '--emit' in sys.argv and not f.exists():
        with f.open('x',encoding='utf-8',newline='') as h:h.write(s.getvalue())
    assert f.read_text(encoding='utf-8')==s.getvalue()
def graph(n,E):
    g=[[]for _ in range(n)]
    for i,j in E:g[i].append(j);g[j].append(i)
    return tuple(tuple(sorted(a))for a in g)
def edges(g):
    return tuple((i,j)for i,a in enumerate(g)for j in a if i<j)
def rooted(g,i,par=-1):
    return '('+''.join(sorted(rooted(g,j,i)for j in g[i]if j!=par))+')'
def canon(g):
    return min(rooted(g,i)for i in range(len(g)))
@lru_cache(None)
def parse(s):
    path=[];E=[];n=0
    for a in s:
        if a=='(':
            if path:E.append((n,path[-1]))
            path.append(n);n+=1
        else:
            assert a==')'
            path.pop()
    assert not path
    return graph(n,E)
@lru_cache(None)
def trees(n):
    if n==1:return ['()']
    H=set()
    for q in trees(n-1):
        E=edges(parse(q))
        for v in range(n-1):H.add(canon(graph(n,E+((v,n-1),))))
    return sorted(H)
def erase(g,v):
    n=len(g)
    return graph(n-1,[(i-(i>v),j-(j>v))for i,j in edges(g)if v not in (i,j)])
def forest(g):
    done=set();F=[]
    for i in range(len(g)):
        if i in done:continue
        A=[i];done.add(i)
        for j in A:
            for v in g[j]:
                if v not in done:A.append(v);done.add(v)
        F.append(min(rooted(g,z)for z in A))
    return tuple(sorted(F))
@lru_cache(None)
def records(F):
    # Every included order has a uniquely specified last vertex.
    if not F:return {0:1}
    blocks=Counter()
    for j,s in enumerate(F):
        g=parse(s)
        for v,a in enumerate(g):
            H=tuple(sorted(F[:j]+F[j+1:]+forest(erase(g,v))))
            blocks[H,len(a)]+=1
    W=Counter()
    for (H,v),k in blocks.items():
        for w,u in records(H).items():W[w*10+v]+=k*u
    return W
def dependence(cols):
    """Reduction modulo P, with a lift of each free column."""
    basis={};ker=[]
    for j,col in enumerate(cols):
        v={w:a%P for w,a in col.items() if a%P}
        row=[0]*len(cols);row[j]=1
        while v:
            i=min(v)
            if i not in basis:
                c=pow(v[i],-1,P)
                basis[i]=({w:a*c%P for w,a in v.items()},[a*c%P for a in row])
                break
            u,prev=basis[i]
            h=v[i]
            for w,z in u.items():
                a=(v.get(w,0)-h*z)%P
                if a:v[w]=a
                else:v.pop(w,None)
            row=[(a-h*b)%P for a,b in zip(row,prev)]
        else:ker.append([a-P if 2*a>P else a for a in row])
    return len(basis),ker
def word(g,p,weights):
    v=w=0
    for i in p:
        w=10*w+weights[i]+sum((v>>j)&1 for j in g[i])
        v|=1<<i
    return w
def relation():
    R=[('n','trees','words','rank_Q','nullity')]
    for n in range(1,10):
        L=trees(n)
        C=[records((s,)) for s in L]
        assert all(sum(z.values())==factorial(n) for z in C)
        D=set().union(*(v.keys()for v in C))
        r,K=dependence(C)
        print('n',n,'types',len(L),'word support',len(D),'rank',r)
        R.append((n,len(L),len(D),r,len(K)))
        assert len(K)==(n==9)
    table('ranks.csv',R)
    a=K[0]
    assert sorted(u for u in a if u)==[-1]*6+[1]*6
    assert all(sum(u*v.get(w,0) for u,v in zip(a,C))==0 for w in D)
    rows=[('side','tree_index','rooted_code','edges')]
    for z in [1,-1]:
        for j,(s,v) in enumerate(zip(L,a),1):
            if v!=z:continue
            G=parse(s)
            rows.append(('A' if z==1 else 'B',j,s,' '.join(f'{i}-{k}'for i,k in edges(G))))
    table('relation9.csv',rows)
    print('A',[r[1] for r in rows[1:7]],'B',[r[1]for r in rows[7:]])
    print('Integer relation verified on',len(D),'words. Multiplicity per side',6*factorial(9))

def piece(g,i,j):
    stack=[(i,j)]
    for u,v in stack:
        stack.extend((a,u)for a in g[u] if a!=v)
    U=[u for u,v in stack]
    return tuple(tuple(U.index(x) for x in g[t]if x in U)for t in U)
def cut_checks():
    total=pairs=0;top=0
    for n in range(2,14):
        for s in trees(n):
            g=parse(s);total+=1
            count=Counter();V=defaultdict(dict)
            for i,j in edges(g):
                for a,b in ((i,j),(j,i)):
                    A=rooted(g,a,b);d=len(A)//2
                    if 2*d>n:continue
                    count[d]+=1
                    B=rooted(g,b,a)
                    U=canon(parse(B))
                    V[d,U][(A,B)]=1
            for (d,U),Z in V.items():
                assert len(Z)<=2
                if len(Z)==2 and d*2<n:
                    assert count[d]<=3
                    assert len({a for a,b in Z})==2
                    pairs+=1;top=max(top,count[d])
    print('Cut check, orders 2 to 13.',total,'trees and',pairs,
          'ambiguous residual types below half. Max pieces there',top)

def compose(n,d):
    if n==1:yield (d,);return
    for i in range(d+1):
        for rest in compose(n-1,d-i):yield (i,)+rest
def cat(w):
    return all(sum(w[:i])<=i for i in range(1,len(w)+1))
def mul(a,b):
    c=Counter()
    for x,t in a.items():
        for y,u in b.items():c[x+y]+=t*u
    return c
def bracket(a,b):
    c=mul(a,b);c.subtract(mul(b,a))
    return {w:z for w,z in c.items() if z}
def comb(w):
    z={w[:1]:1}
    for i in w[1:]:z=bracket(z,{(i,):1})
    return z
@lru_cache(None)
def tests(n):
    if n==0:return [((),{():1})]
    R=[]
    for k in range(1,n+1):
        for w in compose(k,k):
            a=comb(w)
            if not a:continue
            for tails,z in tests(n-k):
                b=mul(a,z)
                if any(cat(u) and h for u,h in b.items()):
                    R.append(((a,)+tails,b))
    return R
def full(g,w):
    powers={i:tuple(map(int,str(i).rjust(len(g),'0'))) for i in set(
        word(g,p,w) for p in permutations(range(len(g))))}
    return Counter(powers[word(g,p,w)]for p in permutations(range(len(g))))
def dot(a,b):return sum(v*b.get(k,0) for k,v in a.items())
def extraction():
    # Every product test from compositions of balanced letter-brackets.
    identities=0
    for m in range(1,6):
        t=tests(m)
        rows=[{w:u for w,u in z.items() if u and cat(w)}for _,z in t]
        r=dependence(rows)[0]
        assert r==len([w for w in compose(m,m) if cat(w)])
        for h in (2,3):
            lifts=[]
            for blocks,z in t:
                lift={(h,):1}
                for v in blocks:lift=bracket(lift,v)
                lifts.append((lift,z))
            roots={rooted(parse(u),j)for u in trees(m+1) for j in range(m+1)}
            for s in roots:
                g=parse(s)
                X=full(g,[h]+[0]*m)
                F=full(erase(g,0),[int(i in g[0]) for i in range(1,m+1)])
                assert F=={k[1:]:v for k,v in X.items() if k[0]==h}
                for lift,z in lifts:
                    assert dot(lift,X)==dot(z,F)
                    identities+=1
        print('Balanced length',m,'spanning rank',r,'tests',len(t))
    print('Repeated mark lift, exact contractions',identities)

def example():
    C=['()','(())','((()))','(()())']
    layer=Counter()
    for p in permutations(range(4)):
        if p>p[::-1]:continue
        sign=(-1)**sum(i>j for a,i in enumerate(p) for j in p[a+1:])
        E=[];A=[];n=0
        for a in p:
            g=parse(C[a]);A.append(n)
            E.extend((i+n,j+n)for i,j in edges(g));n+=len(g)
        E.extend(zip(A,A[1:]))
        j=trees(9).index(canon(graph(9,E)))+1
        layer[j]+=sign
    with (HERE/'relation9.csv').open(encoding='utf-8')as h:
        data={int(r['tree_index']):1 if r['side']=='A' else -1 for r in csv.DictReader(h)}
    assert dict(layer)==data
    print('Twelve path assignments agree with the kernel signs.')
if __name__=='__main__':
    relation();example();cut_checks();extraction()
