import networkx as nx
from collections import Counter
from functools import cache
from math import prod
import random
rng=random.Random(8157)
P=1000000007
A=[0]+[rng.randrange(1,P)for i in range(210)]
ct=Counter()
def mult(X,Y,b):
 out=Counter()
 for i,c in X.items():
  for j,v in Y.items():
   if i+j<=b:out[i+j]=(out[i+j]+c*v)%P
 return out
def test(S,D,k):
 G=S.copy()
 n=len(S);d=len(D);b=2*d
 R=k*n-2*(n-1)
 for v in S:
  for _ in range(k-S.degree[v]):
   i=len(G);G.add_edges_from((i+x,i+y)for x,y in D.edges);G.add_edge(v,i)
 N=len(G)
 def step(G,x,u):
  h={1:1}
  for j in G[x]:
   if j==u:continue
   v,w=step(G,j,x)
   h=mult(h,dict(v)|{0:w},N)
  return h,sum(A[i]*t for i,t in h.items())%P
 h,w=step(D,0,None)
 Q={d:w}
 Q.update({d-i:t for i,t in h.items()})
 out={0:1}
 for _ in range(R):out=mult(out,Q,b)
 # dual numbers for the derivatives of U_T at all h_{N-j}
 def calc(x,u):
  H={1:{-1:1}}
  for j in G[x]:
   if j==u:continue
   T=calc(j,x);B=Counter()
   for s,f in T.items():
    for i,v in f.items():B[i]=(B[i]+A[s]*v)%P
    if N-s<=b:B[N-s]=(B[N-s]+f[-1])%P
   T[0]=B
   J={}
   for i,f in H.items():
    for j,q in T.items():
     z=J.setdefault(i+j,Counter())
     for a,v in f.items():z[a]=(z[a]+v*q[-1])%P
     for a,v in q.items():
      if a>=0:z[a]=(z[a]+v*f[-1])%P
   H=J
  return H
 W=Counter()
 for s,f in calc(0,None).items():
  if N-s<=b:W[N-s]+=f[-1]
  for a,v in f.items():
   if a>=0:W[a]+=A[s]*v
 assert all((W[i]-out.get(i,0))%P==0 for i in range(b+1))
 ct['cases']+=1
 ct['max_n']=max(ct['max_n'],N)
for n in range(1,7):
 for S in (nx.nonisomorphic_trees(n)if n>1 else [nx.empty_graph(1)]):
  for k in range(max(3,max(dict(S.degree).values())),6):
   for d in range(1,5):
    D=nx.path_graph(d) if d<3 else rng.choice(list(nx.nonisomorphic_trees(d)))
    test(S,D,k)
print(ct)
