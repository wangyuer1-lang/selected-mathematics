"""Recover the gcd using the connected-set polynomial scaled by powers of two."""
from math import gcd
from collections import Counter
import networkx as nx

def from_tree(G):
    lengths=[]
    for v in G:
        if len(G[v])==2:continue
        for w in G[v]:
            x,y=v,w;d=1
            while len(G[y])==2:
                x,y=y,next(z for z in G[y]if z!=x)
                d+=1
            lengths.append(d)
    return gcd(*lengths)
def from_C(G):
    # a coefficient at index i is multiplied by 2 to the order of the subtree
    def mul(f,g):
        h=[0]*(len(f)+len(g)-1)
        for i,x in enumerate(f):
            if x:
                for j,y in enumerate(g):h[i+j]+=x*y
        return h
    def dfs(u,p):
        n=1;R=[0,2];D=[0,0]
        for w in G[u]:
            if w==p:continue
            m,r,c=dfs(w,u)
            A=r[:];A[0]-=1<<(m-1);A[1]+=1<<(m-1)
            R=mul(R,A)
            z=mul([-3,1],r)
            B=[(c[i]if i<len(c)else 0)+a//2 for i,a in enumerate(z)]
            D=[(D[i]<<m if i<len(D)else 0)+(B[i]<<n if i<len(B)else 0)for i in range(n+m+1)]
            n+=m
        return n,R,[a+b for a,b in zip(R,D)]
    n,R,C=dfs(0,None)
    C[1]-=sum(len(G[v])==2 for v in G)<<(n-2)
    C[2]+=(n-1)<<(n-2)
    return gcd(*(i-1 for i in range(2,n+1)if C[i]))
ct=Counter()
for n in range(2,16):
    for G in nx.nonisomorphic_trees(n):
        a=from_tree(G);b=from_C(G)
        assert a==b,(n,list(G.edges),a,b)
        ct[b]+=1
print(ct,sum(ct.values()))
assert sum(ct.values()) == 13187
print("PASS: chains")
