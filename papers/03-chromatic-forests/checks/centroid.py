from collections import Counter
from math import comb,prod,factorial
from functools import cache
import networkx as nx
import random
p=1000000007
def U(T,h):
 # pairs are value and first derivative
 def rec(i,j):
  A={1:(1,0)}
  for k in T[i]:
   if k==j:continue
   R,B=rec(k,i)
   R[0]=B
   E=Counter();F=Counter()
   for a,(x,y) in A.items():
    for b,(r,s) in R.items():
     E[a+b]+=x*r;F[a+b]+=x*s+y*r
   A={l:(x%p,F[l]%p) for l,x in E.items()}
  v=sum(h[l][0]*x for l,(x,y)in A.items())
  w=sum(h[l][0]*y+h[l][1]*x for l,(x,y)in A.items())
  return A,(v%p,w%p)
 return rec(next(iter(T)),None)[1][1]
# p is the modulus. k-1 is denoted by e here.
u=137
v=19
@cache
def table(n,k,L,clip):
 K=k-2;r=(K+1)*n+2;out=[]
 for q in range(r+1):
  P=[None,(1,0)]
  for s in range(1,n+1):
   for b in range(K+1,0,-1):
    l=K*s+2-b
    t=0 if (clip and s*2>=n)or b!=1 else u*pow(v,-s,p)%p
    x=t-pow(u,l,p);y=1-pow(u,l,p)
    f=(-1)**s*pow(q,l,p);x*=f;y*=f
    for i in range(l):
     a=comb(l,i)
     x-=a*P[s+i][0];y-=a*P[s+i][1]
    P.append((x%p,y%p))
  P.append((0,0))
  empty=sum(comb(L,i)*P[n+i][1]for i in range(L+1))%p
  g=[1]
  for a in range(r+1):
   if a!=q:g=[(x-a*y)%p for x,y in zip([0]+g,g+[0])]
  w=(-1)**(r-q+n)*g[L]*pow(factorial(q)*factorial(r-q),-1,p)%p
  out.append((P,empty,w))
 return out
def check(H,k,red):
 n=len(H);e=k-1
 d={i:red.get(i,k) for i in H}
 T=H.copy()
 for i in H:
  for j in range(d[i]-len(H[i])):T.add_edge(i,len(T))
 L=len(T)-n;S=table(n,k,L,not red)
 ans=(sum(w*(U(T,P)-b) for P,b,w in S)+1-pow(u,L,p))%p
 a=(u-v*pow(u,e,p))%p
 @cache
 def X(i,j):
  return (a+v*prod(X(h,i)for h in H[i]if h!=j))%p
 @cache
 def size(i,j):
  return 1+sum(size(h,i)for h in H[i]if h!=j)
 if not red:
  C={i for i in H if 2*max(size(h,i)for h in H[i])<=n}
 else:
  o=next(iter(red));C=set()
  for j in red:C.update(nx.shortest_path(H,o,j))
 y=1
 for i in C:
  other=[X(h,i)for h in H[i]if h not in C]
  b=sum(h in C for h in H[i])
  g=prod(other)
  if b==1:g-=pow(u,d[i]-1,p)
  if b==0:g+=(len(other)-1)*pow(u,d[i],p)-pow(u,d[i]-1,p)*sum(other)
  y=y*g%p
 assert ans*pow(v,n-len(C),p)%p==y,(H.edges,k,red,ans,y)
 return len(C)
cts=Counter()
for k in (3,4,5):
 for n in range(2,9):
  for H in nx.nonisomorphic_trees(n):
   if max(dict(H.degree()).values())>k:continue
   c=check(H,k,{})
   cts['central',c]+=1
   E=[i for i in H if len(H[i])<k]
   for l in range(1,min(4,len(E))+1):
    red={i:max(2,len(H[i]))for i in E[:l]}
    check(H,k,red);cts['special',l]+=1
print(cts,sum(cts.values()))
