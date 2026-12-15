"""Verify the connected edge partition matrices and the nine integer kernel vectors."""
from pathlib import Path
import csv
from collections import defaultdict,Counter
from itertools import combinations
import networkx as nx
import numpy as np
from functools import lru_cache
from math import factorial
def addEdge(g):
    for i,j in nx.non_edges(g):
        h=g.copy()
        h.add_edge(i,j)
        yield h
def sortkey(g):
    return tuple(sorted((g.degree(v),tuple(sorted(g.degree(u)for u in g[v])))for v in g))
def iso(items):
    classes=defaultdict(list)
    for g in items:
        bucket=classes[sortkey(g)]
        if not any(nx.is_isomorphic(h,g)for h in bucket):
            bucket.append(g)
            yield g
@lru_cache(None)
def connected(n,m):
    if n>m+1 or n*(n-1)//2<m:return []
    if n==m+1:return [nx.convert_node_labels_to_integers(g) for g in nx.nonisomorphic_trees(n)]
    return list(iso(h for g in connected(n,m-1) for h in addEdge(g)))
def allgroups(m):
    return [g for n in range(2,m+2)for g in connected(n,m)]
def adj(g):
    return tuple(sum(1<<j for j in g[i]) for i in range(len(g)))
def delete(rows,i):
    t=(1<<i)-1
    return tuple((r&t)|((r>>1)&~t) for j,r in enumerate(rows) if j!=i)

def relabel(g,seq):
    return tuple(sum((g[i]>>j&1)<<k for k,j in enumerate(seq))for i in seq)
@lru_cache(None)
def canon(g):
    # Exact canonical adjacency. Every branch ends with a relabelling.
    if len(g)<2:return g
    def rec(L):
        while True:
            masks=[sum(1<<v for v in b)for b in L]
            new=[]
            for b in L:
                D=defaultdict(list)
                for v in b:D[tuple((g[v]&t).bit_count()for t in masks)].append(v)
                new.extend(D[t]for t in sorted(D))
            if len(new)==len(L):break
            L=new
        for i,b in enumerate(L):
            if len(b)==1:continue
            reps=[]
            for v in b:
                if all((g[v]^g[w])&~((1<<v)|(1<<w))for w in reps):reps.append(v)
            if len(reps)==1:continue
            return min(rec(L[:i]+[[v],[w for w in b if w!=v]]+L[i+1:]) for v in reps)
        return relabel(g,sum(L,[]))
    return rec([list(range(len(g)))])
@lru_cache(None)
def words(rows):
    if not rows:return {0:1}
    counts=Counter()
    reps=Counter((r.bit_count(),canon(delete(rows,i)))for i,r in enumerate(rows))
    for (a,u),v in reps.items():
        for w,k in words(u).items():counts[w*16+a]+=k*v
    return dict(counts)
def union(blocks):
    out=[]
    for b in blocks:
        i=len(out)
        out.extend(r<<i for r in b)
    return tuple(out)
@lru_cache(None)
def parts(m,c):
    if m==0:return [()]
    a=1<<(m-1)
    z=[]
    for w in parts(m-1,c):
        if len(w)<c:z.append(w+(a,))
        for j in range(len(w)):z.append(w[:j]+(w[j]|a,)+w[j+1:])
    return z
def columns(g,cap):
    E=list(g.edges())
    n,m=len(g),len(E)
    T=[1<<a | 1<<b for a,b in E]
    sizes=[0]*(1<<m)
    for j in range(1,1<<m):
        b=j&-j
        sizes[j]=sizes[j^b]|T[b.bit_length()-1]
    lengths=list(map(int.bit_count,sizes))
    @lru_cache(None)
    def code(j):
        rows=[0]*n
        mask=sizes[j]
        for i,(a,b) in enumerate(E):
            if j>>i&1:
                rows[a]|=1<<b
                rows[b]|=1<<a
        return canon(relabel(rows,[i for i in range(n) if mask>>i&1]))
    D=[Counter()for i in range(cap+1)]
    for w in parts(m,cap-n+1):
        d=sum(lengths[i]for i in w)
        if d<=cap:
            t=union(sorted(code(j) for j in w))
            D[d][t]+=(-1)**(len(w)-1)*factorial(len(w)-1)
    return D
P=10007
def subkernel(R):
    k=R.shape[1]
    Z=np.eye(k,dtype=np.int64)
    for r in R:
        if not k:break
        c=r@Z%P
        j=np.flatnonzero(c)
        if not len(j):continue
        i=j[0]
        x=Z[:,i]*pow(int(c[i]),-1,P)%P
        Z=np.delete((Z-x[:,None]*c)%P,i,axis=1)
        k-=1
    return Z
def reduce_space(W,D,d):
    keys=sorted({canon(t)for A in D for t in A[d]})
    ids={t:i for i,t in enumerate(keys)}
    C=np.zeros((len(keys),len(D)),dtype=np.int64)
    for j,A in enumerate(D):
        for t,c in A[d].items():C[ids[canon(t)],j]+=c
    C=C@W%P
    nonzero=np.flatnonzero(np.any(C,axis=1))
    T=C[nonzero]
    U=[words(keys[i]) for i in nonzero]
    labels=set().union(*U)
    R=np.zeros((len(labels),len(U)),dtype=np.int64)
    pos={t:i for i,t in enumerate(sorted(labels))}
    for i,col in enumerate(U):
        for t,c in col.items():R[pos[t],i]=c
    R=R%P@T%P

    Z=subkernel(R)
    return W@Z%P
def run(m,cap):
    G=allgroups(m)
    assert len(G)==[0,1,1,3,5,12,30,79,227,710][m]
    assert len({canon(adj(g))for g in G})==len(G)
    profile=[]
    D=[columns(g,cap) for g in G]
    W=np.zeros((0,0),dtype=np.int64)
    for d in range(len(G[0]),cap+1):
        n=sum(len(g)==d for g in G)
        a,b=W.shape
        V=np.zeros((a+n,b+n),dtype=np.int64)
        V[:a,:b]=W
        V[a:,b:]=np.eye(n,dtype=np.int64)
        W=reduce_space(V,D[:a+n],d)
        profile.append(W.shape[1])
        if d>=m+1 and not W.shape[1]:break
    print('edges',m,'orders',len(G[0]),'through',cap,'columns',len(G),'nullities',profile,flush=True)
    assert W.shape==(len(G),9 if m==9 else 0)
    if m==9:assert profile==[0,1,29,104,125,48,9]
    if m==8:assert profile==[0,1,13,19,1,0]
    if m==7:assert profile==[0,1,2,0]
    return G,W

def encode(g):
    return sum(((g[j]>>i)&1)<<(j*(j-1)//2+i)for j in range(len(g)) for i in range(j))
def check_exact(G,A,cap):
    D=[columns(g,cap)for g in G]
    print('max',np.max(np.abs(A)), 'sizes',np.count_nonzero(A,axis=0).tolist(),flush=True)
    for d in range(5,cap+1):
        T={}
        for j,B in enumerate(D):
            for m,k in B[d].items():
                q=canon(m)
                if q not in T:T[q]=[0]*A.shape[1]
                for h,v in enumerate(A[j]):
                    T[q][h]+=k*int(v)
        Z=[Counter()for i in range(A.shape[1])]
        hits=0
        bound=0
        for q,z in T.items():
            if not any(z):continue
            hits+=1
            for i,c in enumerate(z):
                if not c:continue
                bound+=abs(c)*factorial(d)
                for w,b in words(q).items():
                    Z[i][w]+=c*b
        print('verify',d,'graphs',len(T),'nonzero terms',hits,'bound',bound,'fails',sum(any(v.values()) for v in Z),flush=True)
        assert all(not any(v.values()) for v in Z)

def cert(G):
    signs={}
    with (Path(__file__).resolve().parent/'nine.csv').open(encoding="utf-8-sig")as f:
        for line in csv.DictReader(f):
            key=int(line['vertices']),int(line['mask'])
            assert key[0]>=7 and key not in signs
            signs[key]=[int(line['c%d'%j])for j in range(1,10)]
    X=np.array([signs.pop((len(g),encode(canon(adj(g)))),[0]*9)for g in G],dtype=np.int64)
    assert not signs and not np.any(X[:21])
    assert not subkernel(X).shape[1]
    check_exact(G,X,11)
def tree(G):
    # The unique unresolved direction through length 9 at eight edges
    # can be supported entirely on nine-vertex trees.
    T={(len(g),encode(canon(adj(g)))):g for g in G if len(g)==9}
    V=Counter()
    with (Path(__file__).resolve().parent/'tree.csv').open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==12
    for row in rows:
        h=T.pop((int(row['vertices']),int(row['mask'])))
        a=int(row['coefficient'])
        assert a in (-1,1)
        for w,v in words(adj(h)).items():V[w]+=a*v
    assert not any(V.values())
    print('Tree relation at length 9 checked.')
def small():
    # By interchanging edges and nonedges it suffices at order six
    # to check the blocks with at most five edges.
    atlas=nx.graph_atlas_g()
    for d in range(1,7):
        u=0
        for m in range(1+d*(d-1)//2):
            if d==6 and m>5:break
            H=[g for g in atlas if len(g)==d and g.number_of_edges()==m]
            C=[words(adj(g))for g in H]
            S=set().union(*C)
            A=np.array([[v.get(w,0)for v in C]for w in S],dtype=np.int64)
            assert subkernel(A).shape[1]==0
            u+=len(C)
        print('order',d,'full rank blocks checked, total',u)
        assert u==[0,1,2,4,11,34,33][d]

def readout():
    # Length 11. At edge order 9 no lower terms enter the witness.
    from lower import unpack
    table=Counter()
    with (Path(__file__).resolve().parent/'witness.csv').open(encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            n,m,a=map(int,[row['vertices'],row['mask'],row['coefficient']])
            assert m.bit_count()>=9
            if m.bit_count()!=9:continue
            H=unpack(n,m)
            g=nx.Graph()
            g.add_nodes_from(range(n))
            g.add_edges_from((i,j) for j,t in enumerate(H)for i in range(j)if t>>i&1)
            for h,c in columns(g,11)[11].items():table[canon(h)]+=a*c
    # Use only the requested word. In each step remove a last vertex of the right degree.
    w=(0,0)+(1,)*9
    @lru_cache(None)
    def ways(h):
        if not h:return 1
        return sum(ways(canon(delete(h,i)))for i,r in enumerate(h) if r.bit_count()==w[len(h)-1])
    gap=sum(v*ways(h)for h,v in table.items()if v)
    assert gap==-141592320
    print('Weighted eleven-step gap',gap)

def atlas6(m):
    return [g for g in nx.graph_atlas_g()if len(g)==6 and g.number_of_edges()==m and nx.is_connected(g)]
def check():
    import platform
    print('Python',platform.python_version(),'NumPy',np.__version__,'NetworkX',nx.__version__)
    assert all(P%j for j in range(2,101))
    small()
    for m in range(1,10):
        G,W=run(m,m+1+(m>=8))
        if m==8:tree(G)
        if m==9:cert(G)
    for m in range(5,16):
        C=[words(adj(g))for g in atlas6(m)]
        A=np.array([[v.get(w,0)for v in C]for w in sorted(set().union(*C))],dtype=np.int64)
        assert subkernel(A).shape[1]==int(m in (7,8,9))
    print("All connected six-vertex rank bounds checked.")
    readout()
    canon.cache_clear()
    words.cache_clear()
if __name__=='__main__':check()
