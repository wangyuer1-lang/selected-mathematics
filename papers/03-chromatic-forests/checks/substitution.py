import networkx as nx,random
from math import comb
from collections import Counter
from functools import cache
P=1000000007
rng=random.Random(8151)
Z=[-1]+[rng.randrange(P)for _ in range(100)]
t=[rng.randrange(P)for _ in range(30)]
ct=Counter()
def mul(f,g,L):
 v=Counter()
 for i,a in f.items():
  for j,b in g.items():
   if i+j<=L:v[i+j]+=a*b
 return {i:a%P for i,a in v.items()if a%P}
def accum(A,F,c=1):
 for i,v in F.items():A[i]=(A.get(i,0)+v*c)%P
def test(S,D,k):
 n=len(S);K=k-2;L=K*n+2;d=len(D)
 b=sum(D.degree[v]==1 for v in D if v!=0)if d>1 else 1
 a=d-b
 N=n+L*d
 h=[{}]
 w=1;last=0
 while len(h)<=N:
  mx=(K*w+1)//(1+a*K)
  if a:mx=min(mx,(w-1)//a)
  for j in range(last,b*mx+1):
   if len(h)>N:break
   assert len(h)==w+j
   v={}
   if j%b==0:
    l=j//b;s=w-a*l
    v[l]=(-1)**w*(Z[l]+(t[s]if l==K*s+1 else 0))%P
   for i in range(j):accum(v,h[w+i],-comb(j,i))
   h.append({i:r for i,r in v.items()if r})
  w+=1;last=mx*b
 assert all(h[i]=={0:(-1)**(i-1)%P}for i in range(1,d+1))
 G=S.copy()
 for v in S:
  for _ in range(k-S.degree[v]):
   i=len(G);G.add_edge(v,i);G.add_edges_from((i+x,i+y)for x,y in D.edges)
 def walk(v,u):
  A={1:{0:1}}
  for j in G[v]:
   if j==u:continue
   Y,F=walk(j,v);Y[0]=F
   H={}
   for i,f in A.items():
    for y,q in Y.items():accum(H.setdefault(i+y,{}),mul(f,q,L))
   A=H
  R={}
  for i,f in A.items():accum(R,mul(f,h[i],L))
  return A,R
 W=walk(0,None)[1]
 ell=b*L
 for i in range(ell+1):accum(W,h[n+a*L+i],-comb(ell,i))
 assert not any(W.get(i,0)for i in range(L))
 E=list(S.edges)
 v=0
 for mask in range(1,1<<len(E)):
  T=S.copy()
  T.remove_edges_from([e for i,e in enumerate(E)if mask>>i&1])
  x=1
  for C in nx.connected_components(T):
   l=sum(k-S.degree[v]for v in C)
   x=x*(Z[l]+(t[len(C)] if l==K*len(C)+1 else 0))%P
  v+=x
 assert (W.get(L,0)*(-1)**(n+a*L)-v)%P==0,(S.edges,D.edges,k,a,b,W,v)
 ct['cases']+=1;ct['max_n']=max(ct['max_n'],N);ct['branching']+=b>1
for n in range(2,6):
 for S in nx.nonisomorphic_trees(n):
  for k in (3,4):
   if max(dict(S.degree).values())>k:continue
   for d in range(1,6):
    for D in (nx.nonisomorphic_trees(d)if d>1 else [nx.empty_graph(1)]):
     test(S,D,k)
print(ct)
