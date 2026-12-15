from collections import Counter
from math import prod
from functools import cache
import random,networkx as nx
rng=random.Random(9001)
P=1000000007
h=[0]+[rng.randrange(1,P)for _ in range(140)]
ct=Counter()
def mult(f,g,d):
 J=Counter()
 for a,x in f.items():
  for b,y in g.items():
   if a+b<=d:J[a+b]=(J[a+b]+x*y)%P
 return J
def test(S,k,packet):
 G=S.copy()
 N=len(S);d=sum(map(len,packet))
 K=k-2;p=1+K*d
 L=K*N+2
 items=packet*L
 # redistribute at random if the branch sizes permit
 rng.shuffle(items)
 def recut(n,ls):
  if n==0:return []
  for i,A in enumerate(ls):
   if len(A)>n:continue
   v=recut(n-len(A),ls[:i]+ls[i+1:])
   if v is not None:return [A]+v
  return None
 def branch(T,x=0,parent=None):
  R={1:1}
  for y in T[x]:
   if y!=parent:R=mult(R,branch(T,y,x),len(T))
  R[0]=sum(h[j]*v for j,v in R.items())%P
  return R
 D={}
 for v in S:
  n=(k-S.degree[v])*d
  f=recut(n,items)
  if f is None:return
  D[v]={0:1}
  for A in f:
   items.remove(A)
   D[v]=mult(D[v],{len(A)-r:t for r,t in branch(A).items()},d)
   r=len(G);G.add_edge(v,r);G.add_edges_from([(i+r,j+r)for i,j in A.edges])
 def sides(V):
  a={0:1}
  for v in V:a=mult(a,D[v],d)
  return a
 rhs=Counter()
 for x,y in S.edges:
  T=S.copy();T.remove_edge(x,y)
  for V in nx.connected_components(T):
   for j,u in sides(V).items():
    for l,v in sides(set(S)-V).items():
     a=len(V)*p+d-j;b=(N-len(V))*p+d-l
     rhs[a,b]=(rhs[a,b]+u*v)%P
 # direct polynomial derivative in two marking directions
 def both(x,y):
  def sub(i,prev):
   R={1:(1,0,0,0)}
   for j in G[i]:
    if j==prev:continue
    g=sub(j,i)
    w=Counter()
    for a,(p0,p1,p2,p3)in R.items():
     for b,(q0,q1,q2,q3)in g.items():
      f=a+b;w[f,0]+=p0*q0
      w[f,1]+=p1*q0+p0*q1;w[f,2]+=p2*q0+p0*q2
      w[f,3]+=p3*q0+p1*q2+p2*q1+p0*q3
    R={a:tuple(w[a,b]%P for b in range(4))for a,b in w if b==0}
   A=[0]*4
   for a,(f,g,u,v)in R.items():
    A[0]+=f*h[a];A[1]+=g*h[a]+f*(a==x);A[2]+=u*h[a]+f*(a==y)
    A[3]+=v*h[a]+g*(a==y)+u*(a==x)
   R[0]=tuple(v%P for v in A)
   return R
  return sub(0,None)[0][3]
 s=rng.randrange(1,N)
 for j,l in [(d,d),(0,d),(d,0),(d//2,d//2)]:
  a=s*p+d-j;b=(N-s)*p+d-l
  assert both(a,b)==rhs[a,b],(N,d,a,b)
  ct["pairs"]+=1
 ct["trees"]+=1;ct["max n"]=max(len(G),ct["max n"])
for n in range(2,6):
 for S in nx.nonisomorphic_trees(n):
  for k in (3,4):
   if max(dict(S.degree).values())>k:continue
   for a,b in ((1,2),(2,2),(1,3),(3,3)):
    test(S,k,[nx.path_graph(a),nx.star_graph(b-1)])
print(ct)
