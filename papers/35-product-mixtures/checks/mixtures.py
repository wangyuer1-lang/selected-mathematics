"""Exact tests for the local and global identification result. Python >=3.10.
Only the standard library is needed. No sampling and no floating point ranks.
"""
from fractions import Fraction as F
from itertools import product
from math import prod,gcd,lcm
from pathlib import Path
import json,sys
P=1000003

def integral(v):
    d=lcm(*(F(x).denominator for x in v))
    a=[int(x*d)for x in v];g=gcd(*a)
    assert g>0
    return tuple(x//g for x in a)
def jaccols(A):
    C=[]
    for r in A:
        a=list(map(integral,r))
        C.append(a)
        for j,v in enumerate(a):
            for h in range(len(v)-1):
                C.append(a[:j]+[tuple(int(i==h)-int(i==len(v)-1)
                                     for i in range(len(v)))]+a[j+1:])
    return C
def gram(C):
    return [[prod(sum(x*y for x,y in zip(a,b))for a,b in zip(r,s))
                       for r in C]for s in C]
def rank(M):
    # Row reductions over the integers with primitive-part normalization.
    B={}
    for r in M:
        v=list(r)
        for i in range(len(v)):
            x=v[i]
            if not x:continue
            if i not in B:
                z=gcd(*v[i:]);B[i]=[y//z for y in v];break
            r=B[i];z=gcd(r[i],x);a=r[i]//z;b=x//z
            v=[a*y-b*u for y,u in zip(v,r)]
            z=gcd(*v[i+1:])
            if z>1:v=[u//z for u in v]
    return len(B)
def pair(x):return (1-x,x)
def sample(r,m,kind):
    T=[F(i+1,r+2)for i in range(r)]
    A=[]
    for i,t in enumerate(T):
        a=[pair(t)]*m
        if kind=='quadratic':a[-1]=pair(t*t)
        if kind=='cubic':a[-1]=pair(t*t*t)
        if kind=='one-exception'and i==r-1:a[-1]=pair(1-F(1,100))
        if kind=='omitted'and i==r-1:a=[pair(1-F(1,100+j))for j in range(m)]
        if kind=='three-states':a[-1]=(t*t,2*t*(1-t),(1-t)**2)
        if kind=='nonlinear':a=[pair(t**(j+1))for j in range(m)]
        if kind=='no-state-separates':
            assert r==6
            # All six permutations of a three-state distribution.
            from itertools import permutations
            a[-1]=list(permutations((F(1,6),F(2,6),F(3,6))))[i]
        A.append(a)
    assert all(len(set(col))==r for col in zip(*A))
    return A
def direct(C):
    return [[prod(v[b]for v,b in zip(row,cell)) for row in C]
              for cell in product(*(range(len(a))for a in C[0]))]
def tested():
    Z=[]
    for r,m,kinds in [(3,4,['linear','three-states']),(4,5,['linear','one-exception','nonlinear']),
       (5,6,['linear','omitted','three-states','nonlinear']),(6,9,['linear','quadratic','cubic','one-exception','three-states','no-state-separates']),
       (6,10,['linear','quadratic']),(6,11,['linear']),(7,8,['omitted','nonlinear']),
       (10,11,['linear','quadratic'])]:
        for kind in kinds:
            A=sample(r,m,kind)
            C=jaccols(A);M=gram(C);R=rank(M)
            if m<=6:
                W=direct(C)
                assert rank(W)==R
                assert M==[[sum(x*y for x,y in zip(u,v))for u in zip(*W)]for v in zip(*W)]
            if kind=='linear':assert len(C)-R==max(0,2*r-1-m)
            if kind=='quadratic':assert (R==len(C))==(m>=2*r-2)
            if kind=='cubic':assert R==len(C)
            if kind in ('omitted','one-exception'):assert R<len(C)
            Z.append(dict(r=r,m=m,kind=kind,columns=len(C),rank=R,nullity=len(C)-R))
    return Z
def data(m):
    t=list(range(1,2*m+1));c=list(range(1,m))+[F(1,prod(t)*prod(range(1,m)))]
    a=[[F(i)/((2*m+1)*(1+z*i*i)) for z in c] for i in t]
    w=[prod(1+z*i*i for z in c)/(F(i)*prod(i-x for x in t if x!=i))for i in t]
    return t,c,a,w
def law(A,w):
    return [sum(z*prod(p if s else 1-p for s,p in zip(cell,row))
            for row,z in zip(A,w)) for cell in product([0,1],repeat=len(A[0]))]
def minor(M,p=P):
    # Select a nonsingular minor by modular elimination on the moment rows.
    M=[[F(x).numerator*pow(F(x).denominator,-1,p)%p for x in r]for r in M]
    A=[r[:]for r in M];order=list(range(len(M)));d=1
    for i in range(len(M[0])):
        j=next(j for j in range(i,len(M))if A[j][i])
        A[i],A[j]=A[j],A[i];order[i],order[j]=order[j],order[i]
        u=A[i][i];d=d*u%p
        for j in range(i+1,len(M)):
            h=A[j][i]*pow(u,-1,p)%p
            A[j]=[(x-h*y)%p for x,y in zip(A[j],A[i])]
    I=order[:len(M[0])]
    # Independently recompute the determinant on the selected rows.
    assert d==bareiss([M[i]for i in I])%p and d
    return dict(masks=I,determinant_mod_prime=d)
def bareiss(M):
    A=[r[:]for r in M];s=1;d=1
    for i in range(len(A)-1):
        j=next(j for j in range(i,len(A))if A[j][i])
        if i!=j:A[i],A[j]=A[j],A[i];s=-s
        u=A[i][i]
        for j in range(i+1,len(A)):
            for h in range(i+1,len(A)):
                A[j][h],r=divmod(u*A[j][h]-A[j][i]*A[i][h],d)
                assert not r
        d=u
    return s*A[-1][-1]
def moments(a):
    m=len(a[0]);M=[]
    for mask in range(1<<m):
        row=[]
        for T in a:
            y=prod(T[i]for i in range(m)if mask>>i&1)
            row.extend([y]+[y/T[i] if mask>>i&1 else 0 for i in range(m)])
        M.append(row)
    return M
def example():
    t,c,a,w=data(5)
    assert all(0<v<1 for r in a for v in r)
    assert all(len(set(r))==10 for r in zip(*a))
    assert all(w[i]*(-1)**(i+1)>0 for i in range(len(w)))and sum(w)==0
    out=[];Z=[]
    for j in (0,1):
        A=a[j::2];W=[x/sum(w[j::2])for x in w[j::2]]
        assert all(x>0 for x in W) and sum(W)==1
        Z.append(law(A,W))
        assert rank(gram(jaccols([list(map(pair,r))for r in A])))==30
        U=minor(moments(A))
        out.append(dict(nodes=t[j::2],parameters=[[str(x)for x in r]for r in A],
                  weights=list(map(str,W)),minor=U))
    assert Z[0]==Z[1]and sum(Z[0])==1 and min(Z[0])>0
    return dict(prime=P,c=list(map(str,c)),systems=out,
               cells={format(i,'05b'):str(x)for i,x in enumerate(Z[0])})
def main():
    if not __debug__:raise RuntimeError('enable assertions')
    E=example();Z=tested()
    path=Path(__file__).resolve().parent/'expected'/'mixtures.json'
    raw=json.dumps(dict(example=E,families=Z),sort_keys=True,indent=2)+'\n'
    assert raw==path.read_text(encoding='utf8')
    print('PASS',len(Z),'exact Gram ranks. Both 5-component models have all 32 cells equal, determinants',
          [c['minor']['determinant_mod_prime']for c in E['systems']])
if __name__=='__main__':main()
