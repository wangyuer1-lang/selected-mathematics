"""Proof checks for complementation in the squarefree algebra, using only Python integers.
Default: reconstruct every finite block certificate and the minimum-support search.
--quick: check the hand example, the modular family and selected degrees only.
--write: regenerate results/flip.json after the complete check.
"""
import sys,json
from pathlib import Path
from math import comb,prod,factorial
from itertools import combinations,permutations
from collections import Counter

def det(X,p):
 a=[r[:] for r in X]
 z=1
 n=len(a)
 for j in range(n):
  k=next((k for k in range(j,n) if a[k][j]%p),None)
  if k is None:return 0
  if j!=k:
   a[j],a[k]=a[k],a[j]
   z=-z
  z=z*a[j][j]%p;inv=pow(a[j][j],-1,p)
  for i in range(j+1,n):
   b=a[i][j]*inv%p
   if b:
    for l in range(j,n):a[i][l]=(a[i][l]-b*a[j][l])%p
 return z%p
def subs(n,k):return [sum(1<<v for v in t)for t in combinations(range(n),k)]
def mul(f,n,comp=False):
 a=subs(4*n,n);z=(1<<(4*n))-1 if comp else 0
 return [[0 if i&j else f.get(z^i^j,0) for j in a]for i in a]
seed={sum(1<<(int(i)-1)for i in str(t)) for t in [2678,2356,1257,1357,3467,1458,1457,2348,1468]}
S=[subs(8,i) for i in range(9)]
def weights(c):
 return [0 if a.bit_count()%2 or (a.bit_count()==4 and a not in seed) else c[a.bit_count()//2]for a in range(256)]
def gram(v,k,lo=0,parity=None):
 b=[x for j in range(lo,k+1)if parity==None or j%2==parity for x in S[j]]
 return [[v[255^x^y]if x&y==0 else 0 for y in b]for x in b]
def poly(z):return [prod(z-j for j in range(2*k))for k in range(5)]
def bare(A):
 n=len(A)
 sign=1
 p=1
 for i in range(n):
  if A[i][i]==0:
   j=next((j for j in range(i+1,n) if A[j][i]),None)
   if j is None:return 0
   A[i],A[j]=A[j],A[i]
   sign=-sign
  top=A[i]
  z=top[i]
  for v in A[i+1:]:
   a=v[i]
   v[i+1:]=[(u*z-t*a)//p for u,t in zip(v[i+1:],top[i+1:])]
  p=z
 return sign*p
def exactinv(W):
 A=[0]*256
 A[0]=1
 for m in range(1,256):
  if m.bit_count()%2:continue
  i=m
  while i:
   A[m]-=W[i]*A[m^i]
   i=(i-1)&m
 return A

def mark(i):
    return ''.join(str(j+1) for j in range(8)if i>>j&1)
def smallproof(complement):
    A=mul({a:1 for a in seed},2,not complement)
    V=S[2]
    D=bare([r[:]for r in A])
    g={a:set(b for b,x in zip(V,w)if x)for a,w in zip(V,A)}
    order=[]
    while True:
        leaf=next((a for a in g if len(g[a])==1),None)
        if leaf is None:break
        b=next(iter(g[leaf]))
        order.append([mark(leaf),mark(b)])
        del g[leaf],g[b]
        for t in g.values():t.difference_update([leaf,b])
    if complement:
        assert D==0 and A[0]==A[1] and len(order)==12
        assert sorted(map(len,g.values()))==[0,2,2,2]
    else:
        assert D==4 and len(order)==11 and set(map(len,g.values()))=={2}
    return dict(det=D,rank=27 if complement else 28,order=order,
                residue={mark(a):sorted(map(mark,s))for a,s in g.items()})

def coeff(v,z,integer=False):
    g=weights([1]*5 if integer else poly(z))
    if v&2:g=[g[m^255] if m.bit_count()==4 else g[m]for m in range(256)]
    if v&1:
        w=exactinv(g)
        assert w[0]==1
        g=w
    return g

def block(v,k,z,integer=False):
    M=gram(coeff(v,z,integer),k,parity=k%2)
    if v==2 and k==2:
        # Remove the first pair (12) in the ordering empty, 12, 13, ...
        assert M[1]==M[2]
        M=[a[:1]+a[2:]for i,a in enumerate(M)if i!=1]
    return M

def polynomial_audit(v,k):
    # D is the sum of the homogeneous degree bounds of any determinant term.
    rows=[x for j in range(k%2,k+1,2)for x in S[j]]
    if v==2 and k==2:rows.remove(3)
    D=sum(8-2*x.bit_count()for x in rows)
    start=28 if k==3 else 8
    a=[bare(block(v,k,z))for z in range(start,start+D+1)]
    first=[]
    while a:
        first.append(a[0])
        a=[y-x for x,y in zip(a,a[1:])]
    assert len(first)==D+1
    sign=1 if first[0]>0 else -1
    assert all(t*sign>0 for t in first)
    # Direct modular certificates for the small positive even arguments.
    prior=[det(block(v,k,z),1009)for z in range(8,start,2)]
    assert all(prior)
    # Independent modular spot checks of the interpolation.
    for z in (start+D+3,start+2*D+7):
        val=sum(c*comb(z-start,j)for j,c in enumerate(first))
        assert val%1009==det(block(v,k,z),1009)
    return dict(case=v,parityBlock=k,order=len(rows),degree=D,base=start,
                sign=sign,number=len(first),previousResidues=prior,
                valueAtBase=str(first[0]),lastDifference=str(first[-1]))
def pats(d):
 opt=[sum(1<<i for i in s) for s in combinations(range(7),3)]
 labels=set()
 perms=list(permutations(range(d)))
 trans=[[sum(1<<p[j] for j in range(d) if t>>j&1)for t in range(1<<d)] for p in perms]
 for B in combinations(opt,d):
  A=[sum(1<<j for j,b in enumerate(B)if b>>i&1) for i in range(7)]
  if 0 in A:continue
  labels.add(min(tuple(sorted(q[u] for u in A)) for q in trans))
 return [tuple(128+sum(1<<i for i,u in enumerate(a)if u>>j&1)for j in range(d))for a in sorted(labels)]

def edges():
 P=[sum(1<<i for i in s)for s in combinations(range(8),2)]
 lookup={m:i for i,m in enumerate(P)}
 return {i:tuple((j,lookup[i^x])for j,x in enumerate(P) if i&x==x)for i in range(256)if i.bit_count()==4}
L=edges()
def detB(B):
 a=[0]*28
 for b in B:
  for i,j in L[b]:a[i]|=1<<j
 def rec(U):
  if not U:return 1
  j=-1;v=100
  for i in range(28):
   if U>>i&1:
    d=(a[i]&U).bit_count()
    if d==0:return 0
    if d<v:v=d;j=i
  if v==1:
   return -rec(U^(1<<j)^(a[j]&U))
  return bare([[a[i]>>j&1 for j in range(28) if U>>j&1]for i in range(28) if U>>i&1])
 return rec((1<<28)-1)

def minimum_support():
    # Block labels here are the complements of the support of f.
    E={b:sum(1<<i for i,j in v)for b,v in L.items()}
    mask=(1<<28)-1
    vals=[b for b in E if b<128]
    assert len(vals)==35
    counts=[]
    for d in [3,4]:
        P=pats(d)
        assert len(P)=={3:3,4:17}[d]
        for k in range(2*d,9):
            covers=regular=0
            for B in P:
                w=0
                for b in B:w|=E[b]
                need=mask^w
                for R in combinations(vals,k-d):
                    u=0
                    for b in R:u|=E[b]
                    if u&need!=need:continue
                    Z=B+R
                    if d==4 and not all(sum(v>>i&1 for v in Z)==4 for i in range(7)):continue
                    covers+=1
                    if detB(Z):
                        regular+=1
                        assert detB([255^b for b in Z])
            counts.append(dict(minimumDegree=d,blocks=k,patterns=len(P),
                               covers=covers,nonsingular=regular))
    return counts

def binom(n,k):return 0 if k<0 or k>n else comb(n,k)
def main():
    if not __debug__:raise RuntimeError('assertions required')
    quick='--quick' in sys.argv
    cert=dict(support=sorted(map(mark,seed)),original=smallproof(False),
              complement=smallproof(True))
    assert all(1009%i for i in range(2,32))
    cert['n3']=[[det(block(v,k,6),1009)for k in (1,2,3)]for v in (0,2)]
    cert['integer']=[[det(block(v,k,8,True),1009)for k in range(4)]for v in range(4)]
    assert all(all(x) for x in cert['n3']+cert['integer'])
    cert['defects']=[dict(n=n,size=str(comb(4*n,n)),loss=str(binom(4*n-8,n-2)-binom(4*n-8,n-4)))
                     for n in range(2,26)]
    if not quick:
        cert['minimum']=minimum_support()
        cert['polynomials']=[polynomial_audit(v,k) for k in range(4)for v in range(4)]
    path=Path(__file__).resolve().parent/'expected'/'flip.json'
    raw=json.dumps(cert,indent=2,sort_keys=True)+'\n'
    old=json.loads(path.read_text(encoding='utf-8'))
    if quick:assert all(v==old[k]for k,v in cert.items())
    else:assert cert==old
    print('PASS',cert['original']['det'],cert['complement']['rank'],cert['n3'],cert['integer'])
    if not quick:
        print('patterns',[(t['covers'],t['nonsingular'])for t in cert['minimum']])
        print('signs',[p['sign']for p in cert['polynomials']])
if __name__=='__main__':main()
