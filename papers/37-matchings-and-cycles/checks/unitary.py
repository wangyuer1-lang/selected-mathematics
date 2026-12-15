"""Exact checks for restricted total domination and cyclic serving lists."""
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import sys,json
from itertools import product,combinations,permutations
from math import gcd
from unitary_audit import audit
from collections import defaultdict,Counter
X=list(range(15))
# row x, col y encoded r=5*x+y. Distinct digit on each.
def attack(i,j):return i//5!=j//5 and i%5!=j%5
adj=[sum(1<<j for j in X if attack(i,j))for i in X]
allbits=2**15-1
def digits(m):return [i for i in X if m>>i &1]
def sig(m):
 D=digits(m)
 return tuple([sum(i//5==x for i in D) for x in range(3)]+[sum(i%5==x for i in D) for x in range(5)])
@lru_cache(None)
def covers(mask):
 a=0
 for i in digits(mask):a|=adj[i]
 return a==allbits
@lru_cache(None)
def match(A,B):
 # Hard cap at 4 per parity.
 l=digits(A);r=digits(B)
 for k in range(3,min(len(l),len(r))+1):
  for a in combinations(l,k):
   if not covers(sum(1<<i for i in a)):continue
   for b in combinations(r,k):
    if not covers(sum(1<<i for i in b)):continue
    for u in permutations(a[1:]):
     w=a[:1]+u+a[:1]
     for v in permutations(b):
      if all(attack(w[i],v[i]) and attack(w[i+1],v[i]) for i in range(k)):return 2*k
 return 0
def generate():
 moves=[[5*u[i//5]+v[i%5]for i in X]for u in permutations(range(3))for v in permutations(range(5))]
 P={};R=defaultdict(list);S={}
 for n in range(3,6):
    P[n]=set()
    for x in combinations(X,n):
        m=sum(1<<i for i in x)
        if covers(m):P[n].add(m);R[sig(m)].append(m)
    if n>4:continue
    S[n]=[]
    U=P[n].copy()
    while U:
        x=min(U);S[n].append(x)
        U-=set(sum(1<<z[i]for i in digits(x)) for z in moves)
 return P,R,S

def minimum():
    # Normalize just the smaller layer of the first support by permutations of rows and columns.
    P,R,S=generate()
    assert [len(P[k]) for k in (3,4,5)]==[60,900,2700]
    assert [len(S[k]) for k in (3,4)]==[1,6]
    table={}
    for n in range(6,9):
        c=Counter()
        for a in range(3,n//2+1):
            for x in S[a]:
                for y in P[n-a]:
                    for v in R[sig(x)]:
                        if x==v or (v&x&y)!=(x&y) or (v|(x|y))!=(x|y):continue
                        w=x^y^v
                        if w not in P[n-a]:continue
                        assert sig(w)==sig(y) and x&y==v&w and x|y==v|w
                        aa,bb=match(x,y),match(v,w)
                        assert aa==bb and aa in (0,6)
                        c[aa]+=1
        table[str(n)]=[c[0],c[6]]
    assert list(table.values())==[[11,0],[129,0],[1036,18]]
    return table

def edge(i,j,N=30):
    return gcd(i-j,N)==1
def serve(A,N=30):
    return all(any(edge(x,y,N)for y in A)for x in range(N))
def example():
    A=[0,2,3,4,5,16,19,21,25]
    B=[1,2,3,4,5,6,10,15,19]
    C=[2,3,4,5,6,19]
    reports={}
    for i,j in combinations([2,3,5],2):
        f=lambda L:Counter((x%i,x%j)for x in L)
        assert f(A)==f(B)
        reports[str(i)+'x'+str(j)]=[[f(A)[x,y]for y in range(j)]for x in range(i)]
    assert not any(serve(T)for X in (A,B)for T in combinations(X,5))
    assert serve([0,2,3,4,5,19]) and serve(C)
    assert all(edge(x,y) for x,y in zip(C,C[1:]+C[:1]))
    assert [x for x in A if edge(7,x)]==[0]
    assert [x for x in A if edge(0,x)]==[19]
    return dict(A=A,B=B,reports=reports,cycle_B=C,forced_A=[7,0,19])

def insertions():
    count=[]
    for N in [9,14]:
        moves=0
        for a,b,c,d in permutations(range(N),4):
            if not all(edge(i,j,N)for i,j in [(a,b),(b,c),(c,d)]):continue
            rest=set(range(N))-{a,b,c,d}
            if N==9:
                for x in rest:
                    if edge(x,a,N) and edge(x,b,N):
                        path=(a,x,b,c,d)
                        assert all(edge(i,j,N)for i,j in zip(path,path[1:]))
                        moves+=1
            elif a%2==0:
                for x,y in permutations(rest,2):
                    if all(edge(i,j,N)for i,j in [(x,b),(x,d),(y,a),(y,c)]):
                        path=(a,y,c,b,x,d)
                        assert x%2==0 and y%2==1
                        assert all(edge(i,j,N)for i,j in zip(path,path[1:]))
                        moves+=1
        assert moves>0
        count.append([N,moves])
    return count

def translate():
    # Signed f = uniform plus a multiple of delta_0 - delta_1.
    # |hat f(j)| <= 2/7 at nonzero frequencies.
    N=30
    E=[x for x in range(N) if x%2 and x%3 in [0,1]and x%5 in [0,1,2]]
    alpha=F(len(E),N)
    f=[F(1,N)+F(int(x==0)-int(x==1),7)for x in range(N)]
    err=sum((sum(f[(x+t)%N]for x in E)/alpha-1)**2 for t in range(N))/N
    assert err<=F(4,49)/alpha
    # Check the sharper translate identity by counting the symmetric difference.
    assert err==F(len(set(E)^{(x+1)%N for x in E}),49*N)/alpha**2
    counts={}
    for N in [15,30,60,105]:
        G=range(N)
        nb=[{y for y in G if edge(x,y,N)}for x in G]
        mins=min(len(nb[x]&nb[y]) for x,y in combinations(G,2) if N%2 or (x-y)%2==0)
        assert all(len(R)==len(nb[0])for R in nb)
        assert 2*N*mins>=len(nb[0])**2
        counts[str(N)]=[len(nb[0]),mins]
    return dict(relative_second_moment=str(err),degrees_and_compatible_minima=counts)
def bins():
    total=0
    for R in range(1,11):
        u=2*R
        for L in range(2,23):
            for p in range(2*u,351):
                a=min(L,p//u)
                d=p//(u*a)
                assert 2<=a and u*a*d<=p<=2*u*a*d
                loads=Counter(i%a for i in range(L))
                assert max(loads.values())==(L+a-1)//a
                assert all(i%a!=(i+1)%a for i in range(L-1))
                assert a==L or (p<L*u and (max(loads.values())-1)*p<=2*L*u)
                total+=1
    return total
if __name__=='__main__':
    data=dict(example=example(),minimum_counts=minimum(),insertions=insertions(),
              translate=translate(),bin_sizes=bins(),audit=audit())
    dest=Path(__file__).resolve().parent/'expected'/'unitary.json'
    assert data==json.loads(dest.read_text(encoding='utf-8'))
    print('PASS',data)
