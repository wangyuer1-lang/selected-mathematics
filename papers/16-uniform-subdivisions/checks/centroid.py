"""Check the four centroid identities at two specializations per tree."""
from collections import Counter
import networkx as nx
P=1000003
def Ltab(G,Y,Z):
    def at(v,p):
        n=1;S=Y;B=0
        for w in G[v]:
            if w==p:continue
            k,r,c=at(w,v)
            n+=k;S=S*(Z+r)%P;B=(B+c+(Z-1)*r)%P
        return n,S,(S+B)%P
    L=Counter();Q=Counter();D={}
    for v in G:
        for w in G[v]:
            k,r,c=at(v,w);L[k]+=r;Q[k]+=c;D[v,w]=(k,r,c)
    return L,Q,D,at(0,None)[2]
def test(G,y,z):
    n=len(G);h=n//2;l=1-y-z;d=2*l+z
    L,Q,D,C=Ltab(G,y,z)
    J=[(l*L[s]+Q[s+1]-Q[s])%P for s in range(n)]
    edges=[(v,w)for (v,w),(k,r,c) in D.items()if k==h]
    if n%2==0 and edges:
        assert len(edges)==2
        A,B=[D[e][1]for e in edges]
        v=z*sum(J[:h])-(1-y)*C
        assert (v-y*z*(A+B)+(1-y)*A*B)%P==0
        return 'equal'
    if n%2 and len(edges)==2:
        A,B=[D[e][1]for e in edges]
        v=z*sum(J[:h+1])-(1-y)*C-2*y*z*z+y*z*z*(1-y)
        assert (v-y*(y*z*(A+B)-(1-y)*A*B))%P==0
        return 'two'
    if n%2 and len(edges)==1:
        a,b=edges[0]
        A=D[a,b][1];B=D[b,a][1]
        assert G.degree[b]>=3
        w=z*C-2*(z*sum(J[:h+1])-l*C)+z*J[h]
        assert (w-d*A*B+y*z*A-z*(1-z-2*y)*B)%P==0
        assert (d*w-y*z*z*(1-z-2*y)-(d*A+z*(1-z-2*y))*(d*B-y*z))%P==0
        return 'one'
    k=(n-1)//2
    assert Q[k+1]==0
    assert (l*C-z*sum(J[:k+1])-l*(C-z*sum(L[s]for s in range(1,k+1))))%P==0
    return 'gap'
ct=Counter()
for n in range(2,15):
    for G in nx.nonisomorphic_trees(n):
        for y,z in [(7,4),(13,29)]:ct[test(G,y,z)]+=1
print(ct,sum(ct.values()))
assert sum(ct.values()) == 10892
print("PASS: centroid")
