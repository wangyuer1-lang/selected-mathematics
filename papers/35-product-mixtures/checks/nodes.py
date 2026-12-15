"""Rational checks for the isolated pair family and the minimal extension test.
Python >=3.10. Requires mixtures.py in this folder. The trigonometric routine
only proposes rounded rational nodes. All mathematical checks are exact.
"""
from itertools import permutations,combinations,product
from fractions import Fraction as F
from math import prod,factorial,cos,pi
from pathlib import Path
from mixtures import data,moments,minor,rank,integral,P
import sys,json

def gradient(Z,c):
    x=[[1/F(i)+v*i for v in c]for i in Z]
    M=[[(j,5)]+[((j+k)%5,(j-k)%5)for k in (1,2)]for j in range(5)]
    assert len({tuple(sorted(e))for edges in M for e in edges})==15
    g=[F(0)]*32
    for p in permutations(range(6)):
        coeff=F(1);b=[0]*5
        for j,edges in enumerate(M):
            for u,v in edges:
                w,h=p[u],p[v]
                if h==5:b[j]=-x[w][j]
                elif w==5:coeff=-coeff;b[j]=-x[h][j]
                else:coeff*=x[h][j]-x[w][j]
        A=[coeff]
        for y in b:A=[u*y for u in A]+A
        g=[y+w for y,w in zip(g,A)]
    return g
def checkfive(t,c,a,uniform):
    g=gradient(t[::2],c)
    b=[1/prod(F(x)-y for y in c if y!=x) for x in c]
    L=-1/prod(c);D=g[1]/(L*b[0]*c[0]);K=g[3]/D/(b[0]*b[1]*(c[0]-c[1])**2)
    assert K*K+4*L
    for h,z in enumerate(g):
        I=[i for i in range(5)if h>>i&1]
        w=prod((c[i]-c[j])**2 for i,j in combinations(I,2))
        expected={1:L*prod(b[i]*c[i]for i in I),2:K*w*prod(b[i]for i in I),
                  3:w*prod(b[i]/c[i]for i in I)}.get(len(I),0)
        assert z==D*expected
    if not uniform:
        assert g[1]==F(-15853825003042568402380799,252379413804440302734375)
        assert mod(g[1])==185881
    assert K==-(prod(t[::2])+prod(t[1::2]))
    return dict(linear=str(g[1]),K=str(K),L=str(L),discriminant=str(K*K+4*L),
                minor=[minor(moments(a[j::2]))for j in (0,1)])
def mod(x):return x.numerator*pow(x.denominator,-1,P)%P
def jacrank(A):
    n=len(A[0]);z=[[mod(x)for x in r]for r in A]
    inv=[[pow(y,-1,P)for y in r]for r in z]
    B={}
    for S in range(1<<n):
        v=[]
        for h,values in enumerate(z):
            u=prod(values[j]for j in range(n)if S>>j&1)%P
            v.extend([u]+[u*inv[h][j]%P if S>>j&1 else 0 for j in range(n)])
        for i in range(len(v)):
            y=v[i]
            if not y:continue
            if i in B:v=[(x-y*w)%P for x,w in zip(v,B[i])]
            else:
                q=pow(y,-1,P);B[i]=[x*q%P for x in v];break
        if len(B)==n*(n+1):return len(B)
    return len(B)
def uniform_data(m):
    n=2*m-1
    t=[1+F(round((1-cos(pi*i/n))*10**9),2*m*10**9)for i in range(2*m)]
    c=[F(29,10)+F(i,10*m)for i in range(1,m)]
    c.append(1/(prod(t)*prod(c)))
    A=[[x/(2*(1+y*x*x))for y in c]for x in t]
    w=[prod(1+y*x*x for y in c)/(x*prod(x-v for v in t if v!=x))for x in t]
    return t,c,A,w
def squares(A,w):
    # All 2^m cells, using common denominators inside each component.
    from math import lcm
    rows=[];d=[]
    for row,v in zip(A,w):
        X=[v.numerator];T=v.denominator
        for p in row:
            X=[x*(p.denominator-p.numerator)for x in X]+[x*p.numerator for x in X]
            T*=p.denominator
        rows.append(X);d.append(T)
    L=lcm(*d);u=[L//h for h in d]
    assert all(sum(x*y for x,y in zip(col,u))==0 for col in zip(*rows))
    return len(rows[0])
def edges(A,c,t,m):
    M=[[F(1)]*(2*m)]+[list(r)for r in zip(*A)]
    def T(i,j):return [r[i]*r[j]for r in A]
    B=M+[T(0,i)for i in range(1,m-1)]
    assert rank([integral(r)for r in B])==2*m-1
    assert rank([integral(r[:2*m:2])for r in B])==rank([integral(r[1:2*m:2])for r in B])==m
    assert sum(t)**2*c[-1] < F(9,4)
    # Compare the graph formula with all 1024 graphs at m=5.
    if m!=5:return None
    A0=prod(t)
    q=[F(1)]
    for z in t:q=[a-z*b for a,b in zip([0]+q,q+[0])]
    b=[sum(a*(-1/x)**j for j,a in enumerate(q[::2]))/A0/prod(1-y/x for y in c if y!=x)for x in map(F,c)]
    assert not sum(b) and b[-1]!=0
    allE=list(combinations(range(m),2));T0=[integral(T(i,j))for i,j in allE]
    M0=[integral(r)for r in M]
    hist={}
    for mask in range(1024):
        S=list(range(m));rows=list(M0)
        for h,(i,j)in enumerate(allE):
            if mask>>h&1:
                a,d=S[i],S[j];S=[a if y==d else y for y in S];rows.append(T0[h])
        rankG=rank(rows);hist[str(rankG)]=hist.get(str(rankG),0)+1
        assert rankG==2*m+1-len(set(S))-int(all(sum(b[i]for i in range(m)if S[i]==u)==0 for u in set(S)))
    return hist
def inspect(m,uniform):
    t,c,A,w=(uniform_data if uniform else data)(m)
    t=list(map(F,t));c=list(map(F,c))
    assert sum(w)==0 and prod(t)*prod(c)==1
    assert all(w[i]*(-1)**(i+1)>0 for i in range(len(w)))
    assert all(0<v<1 for row in A for v in row)
    gap=min(abs(x-y) for col in zip(*A)for x,y in combinations(col,2))
    assert gap>0 and len(set(c))==m
    for j in (0,1):
        W=[x/sum(w[j::2])for x in w[j::2]]
        assert prod(t[j::2])**2*prod(c)!=1
        if m%2==0:assert all(prod(t[j::2])*prod(u)!=1 for u in combinations(c,m//2))
        if uniform:assert min(W)>F(1,20*m) and max(W)<F(20,m)
    if uniform:
        assert gap>F(1,300*m**3)
        assert all(F(1,12)<p<F(11,12)for row in A for p in row)
    J=[jacrank(A[j::2])for j in (0,1)]
    assert J==[m*(m+1)]*2
    return dict(m=m,t=list(map(str,t)),c=list(map(str,c)),uniform=uniform,
            gap=str(gap),JacobianMod=J,cells=squares(A,w),repairs=edges(A,c,t,m),
            degreeSix=checkfive(t,c,A,uniform) if m==5 else None)
def main():
    if not __debug__:raise RuntimeError('enable assertions')
    Z=[inspect(m,s)for m in range(5,11)for s in (False,True)]
    record=dict(families=Z,prime=P)
    path=Path(__file__).resolve().parent/'expected'/'nodes.json'
    raw=json.dumps(record,sort_keys=True,indent=2)+'\n'
    assert raw==path.read_text(encoding='utf8')
    print('PASS',len(Z),'pairs,',sum(z['cells']for z in Z),'cells, rank tests, both sextics and 2048 graphs')
if __name__=='__main__':main()
