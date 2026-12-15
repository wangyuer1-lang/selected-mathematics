from collections import Counter
from functools import cache
from itertools import combinations_with_replacement,product
from math import prod
def mul(fs):
 q=Counter({():1})
 for f in fs:
  g=Counter()
  for a,b in q.items():
   for c,d in f.items():g[tuple(sorted(a+c))]+=b*d
  q=g
 return q
@cache
def card(t):return 1+sum(map(card,t))
def close(f,n):
 out=Counter()
 for a,b in f.items():
  assert n>sum(a)
  out[tuple(sorted(a+(n-sum(a),)))]+=b
 return out
@cache
def Q(t):
 f=mul(Q(a) for a in t)
 return f+close(f,card(t))
def cut(q,w):
 return tuple(sorted((a,b)for a,b in q.items()if sum(a)<=w))
def bound(t):
 if not t:return 0
 d=max(map(card,t))
 m=sum(card(i)==d for i in t);r=len(set(i for i in t if card(i)==d))
 l=min(m,2*r)
 k=bound(tuple(i for i in t if card(i)<d))
 return max(k,l*d+min(d,k))
def forests(n,types):
 if n==0:yield ();return
 for i,t in enumerate(types):
  if card(t)>n:break
  for q in forests(n-card(t),types[:i+1]):yield (t,)+q
types=[];cnt=Counter()
for n in range(1,11):
 types.extend(list(forests(n-1,types)))
 buckets={}
 fs=list(forests(n,types))
 B=Counter(bound(f) for f in fs)
 tables=[mul(Q(t) for t in f)for f in fs]
 for w in B:
  if w>=n:continue
  groups=Counter(cut(q,w)for q in tables)
  for f,q in zip(fs,tables):
   if bound(f)==w:
    assert groups[cut(q,w)]==1
    cnt['saved']+=1
 cnt['total']+=len(fs)
print(cnt)
