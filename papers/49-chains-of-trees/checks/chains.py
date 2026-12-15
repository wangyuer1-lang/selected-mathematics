import networkx as nx
from collections import Counter,defaultdict
from itertools import combinations
from functools import cache
from math import prod
def instances(n):
 for H in nx.nonisomorphic_trees(n):
  @cache
  def tag(i,j=-1):return tuple(sorted(tag(k,i) for k in H[i] if k!=j))
  groups=defaultdict(list)
  for i in H:groups[tag(i)].append(i)
  for A,B in combinations(groups.values(),2):
   if len(A)<2 or len(B)<2:continue
   b=B[0]
   by={nx.shortest_path_length(H,a,b):(a,b) for a in A}
   if len(by)>=2:yield H,tuple(by[d]for d in sorted(by))

from itertools import product
def pathof(H,L,W):
 n=len(H);T=nx.Graph();m=len(W)
 for i in range(m+2):T.add_edges_from((u+i*n,v+i*n)for u,v in H.edges)
 Z=[L[0]]+[L[x] for x in W]+[L[0]]
 T.add_edges_from(((i-1)*n+Z[i-1][1],i*n+Z[i][0])for i in range(1,m+2))
 return T
@cache
def size(t):return 1+sum(size(c)for c in t)
def mul(A,B,K):
 C=Counter()
 for u,p in A.items():
  for v,q in B.items():
   if len(u)+len(v)<=K:C[tuple(sorted(u+v))]+=p*q
 return C
def close(A,n,K):
 C=Counter()
 for u,p in A.items():
  if len(u)<K:C[tuple(sorted(u+(n-sum(u),)))]+=p
 return C
@cache
def pr(t,K):
 A=Counter({():1})
 for c in t:
  P=pr(c,K)
  A=mul(A,P+close(P,size(c),K),K)
 return A
def ut(t,K):return close(pr(t,K),size(t),K)

def proto(A,B,r,w):
 H=nx.Graph();H.add_node(0)
 def attach(base,t):
  s=len(H);H.add_edge(base,s)
  for q in t:attach(s,q)
  return s
 def arm(D):
  v=0
  for i in range(r-1):v=attach(v,())
  for q in D:attach(v,q)
  return v
 a=arm(A);b=arm(B);L=[(a,b)]
 for j in range(w-1):
  s=len(H);H.add_edges_from([(i+s,j+s)for i,j in list(H.edges)])
  if j==w-2:H.add_edge(0,s)
  else:
   H.add_edges_from([(0,2*s),(s,2*s)])
   H=nx.relabel_nodes(H,{0:2*s,2*s:0},copy=True)
  L.append((s+a,b))
 def iso(i,j=-1):return tuple(sorted(iso(k,i)for k in H[i] if k!=j))
 assert len({iso(i)for i,j in L})==1 and iso(a)!=iso(b)
 return H,tuple(L)
def tupleof(G):
 def t(i,j):return tuple(sorted(t(k,i)for k in G[i] if k!=j))
 return t(0,-1)
def check(H,L,U,V,k):
 X,Y=(tupleof(pathof(H,L,t))for t in (U,V))
 K=k+3
 A,B=ut(X,K),ut(Y,K)
 Q=[d for d in A.keys()|B.keys()if A[d]!=B[d]]
 assert Q and min(map(len,Q))==K,(len(H),L,U,V,Q[:2],K)
 return max(max(x)for x in Q),len(Q)

ct=Counter()
for n in range(4,11):
 for H,L in instances(n):
  for u,v in [((0,1),(1,0)),((0,0,1,1),(0,1,0,1)),((0,0,1,1),(1,1,0,0))]:
   check(H,L,u,v,0);ct[n,len(L)]+=1
  pr.cache_clear()
print('unequal',sum(ct.values()),ct,flush=True)
A=((),());B=(((),),)
for r in [2,3]:
 for w in [2,3,4]:
  H,L=proto(A,B,r,w);print(r,w,len(H),flush=True)
  if w<4:
   for u in [(0,1),(w-1,0)]:
    print(u,check(H,L,u,u[::-1],1),flush=True);pr.cache_clear()
  if w>=3:
   u=(0,1,2,1);v=(1,1,2,0)
   print('mixed',check(H,L,u,v,0),flush=True);pr.cache_clear()
A,B=A+(B,),B+(A,)
H,L=proto(A,B,2,2)
print('deeper',len(H),check(H,L,(0,1),(1,0),2))

from math import comb
def hist(G,M,r):
 n=len(G);N=n-M
 def rec(i,p):
  L=1;D={(0,0):(1,0)}
  for j in G[i]:
   if j==p:continue
   s,C=rec(j,i)
   L+=s
   if s<=N:
    for (u,w),(a,b) in list(C.items()):
     x,y=C.get((s,w+1),(0,0))
     C[s,w+1]=x+a,y+b+(s-u==r)*a
   else:assert s<M
   V={}
   for (i1,j1),(p1,q1) in D.items():
    for (i2,j2),(p2,q2) in C.items():
     if i1+i2>N:continue
     k=(i1+i2,j1+j2);x,y=V.get(k,(0,0))
     V[k]=x+p1*p2,y+p1*q2+p2*q1
   D=V
  return L,D
 def center(i,j,n):
  s=1
  for v in G[i]:
   if v==j:continue
   w,h=center(v,i,n)
   if h is not None:return 0,h
   s+=w
   if w>n//2:return 0,v
  return s,None
 piv=center(0,-1,n)[1] or 0
 S=rec(piv,-1)[1]
 return Counter({j:b for (u,j),(a,b)in S.items()if u==N and b})
def jq(r,k,w):
 A=((),());B=(((),),)
 for j in range(k-1):A,B=A+(B,),B+(A,)
 H,L=proto(A,B,r,2)
 d=len(H);t=1+next(i for i in range(len(w))if w[i]!=w[-1-i])
 N=t*d+d//2;n=(2+len(w))*d
 M=n-N
 X=hist(pathof(H,L,w),M,r)
 Y=hist(pathof(H,L,w[::-1]),M,r)
 a=Counter(X);a.subtract(Y)
 if a[k+2]<0:a=Counter({i:-v for i,v in a.items()})
 Z=N-r-k-4
 assert a==Counter({k+2+i:comb(Z,i)for i in range(Z+1)}),(r,k,w,d,M,X,Y,a)
 print(n,r,k,t,M,N,Z,X[k+2],Y[k+2],sum(a.values()),flush=True)
for r,k in [(2,1),(3,1),(2,2),(3,2),(2,3),(4,3),(2,4),(6,1)]:
 jq(r,k,(0,1))
jq(2,1,(0,0,1,0))
jq(4,2,(1,1,0,1))
