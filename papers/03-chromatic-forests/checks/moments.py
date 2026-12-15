from math import comb
from fractions import Fraction as F
from collections import Counter
def rank(R):
 R=[list(map(F,t))for t in R]
 u=0
 for j in range(len(R[0])):
  i=next((i for i in range(u,len(R))if R[i][j]),None)
  if i is None:continue
  R[i],R[u]=R[u],R[i];v=R[u][j]
  R[u]=[x/v for x in R[u]]
  for i in range(u+1,len(R)):
   v=R[i][j]
   if v:R[i]=[a-v*b for a,b in zip(R[i],R[u])]
  u+=1
 return u
ct=Counter()
for r in range(1,9):
 for a in range(1,2*r+1):
  M=[[comb(j+i-1,i)for j in range(a,2*r+1)]for i in range(2*r-a+1)]
  assert rank(M)==len(M)
  ct["rank"]+=1
 for d in range(2,6):
  def make(par):
   A={0:1}
   # after dividing out the common factor, y has lowest weight d
   for j in range(par,2*r+1,2):
    b=comb(2*r,j);B=Counter()
    for i,v in A.items():
     for l in range(min(2*r-i,b)+1):B[i+l]+=v*comb(b,l)*j**l
    A=B
   return A
  L,R=make(0),make(1)
  assert min(i*d for i in range(2*r+1)if L[i]!=R[i])==2*r*d
  ct["sharp"]+=1
print(ct)
