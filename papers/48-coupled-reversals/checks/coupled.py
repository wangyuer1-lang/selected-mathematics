"""Finite checks for coupled.py. Only Python's standard library is used.
Run with assertions enabled. No files are changed unless --write is supplied.
"""
import itertools as it
import json
import sys
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path

def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(z,w):
    a,b=z;c,d=w
    return a*c-b*d,a*d+b*c-b*d
def bar(z):return z[0]-z[1],-z[1]
def scale(x,d):return tuple(t*d for t in x)
def tr(z):return 2*z[0]-z[1]
def root(t):return ((1,0),(0,1),(-1,-1))[t%3]
U=(1,3)
def coords(g):
    a,c,b,d,h,k,i,j,l=g
    z=scale(mul(root(a),U if i==1 else bar(U)),j)
    w=tuple(root(e+s*r)for e,r in zip((h,k,-h-k+l),(c,b,d))for s in (1,-1))
    return z,w
def left(t,g):
    return tuple((t[r]+t[6+r//2]*g[r])%3 for r in range(6))+tuple(t[i]*g[i]for i in (6,7,8))
def act(t,p):
    a,c,b,d,h,k,i,j,l=t
    z,w=p
    x=scale(mul(root(a),z if i==1 else bar(z)),j)
    y=[]
    for n,(u,r,flip)in enumerate(zip((h,k,-h-k),(c,b,d),(i,j,j))):
        for s in (1,-1):
            v=w[2*n+int(s*l*flip==-1)]
            y.append(mul(root(u+s*r),v if l==1 else bar(v)))
    return x,tuple(y)
def arrays():
    x=[];y=[];tallies=[0]*7;uallies=[0]*7
    generators=[]
    for j in range(9):
        g=[0]*6+[1]*3
        g[j]=1 if j<6 else -1
        generators.append(tuple(g))
    seen={}
    for v in it.product(range(3),repeat=6):
        for e in it.product((1,-1),repeat=3):
            g=v+e
            point=coords(g)
            seen[g]=point
            z,w=point
            a=tr(mul(U,z));b=sum(tr(mul(U,h))for h in w)
            x.append(50+a+b+e[0]*e[2])
            y.append(50+a+b-e[0]*e[2])
            for k in range(7):
                tallies[k]+=e[0]*a**k
                uallies[k]+=e[2]*b**k
    count=0
    for t in generators:
        for g,p in seen.items():
            assert act(t,p)==seen[left(t,g)]
            count+=1
    n=len(x)
    delta=[sum(a**i-b**i for a,b in zip(x,y))for i in range(1,14)]
    assert n==5832 and sum(x)==sum(y)==291600
    assert (min(x),max(x),min(y),max(y))==(14,89,15,88)
    assert delta==[0]*12+[10589741315112960000]
    assert not any(tallies[:6]+uallies[:6])
    assert 26*comb(12,6)*tallies[6]*uallies[6]==delta[-1]*n
    return dict(size=n,transitions=count,total=sum(x),delta=list(map(str,delta)),
                meanPlane=str(Fraction(tallies[6],n)),meanSix=str(Fraction(uallies[6],n)),
                x=sorted(Counter(x).items()),y=sorted(Counter(y).items()))

def relation(j):
    m=2*j+2
    null=[]
    for w in it.product((-1,0,1),repeat=m):
        if any((w[h]-w[h+1])%3 for h in range(0,m,2)):continue
        if any((w[h]+w[h+1]-w[-2]-w[-1])%3 for h in range(0,m-2,2)):continue
        null.append(w)
    assert null==[(v,)*m for v in (-1,0,1)]
    return null
def limiting_values_15(u,v,c):
    return [3*(16*u+24*v+14*c),5*(10*u+12*v+8*c),
            3*(18*u+21*v+12*c),15*(5*u+7*v+c)]
def assignment(u,v,c):
    n=u+v;a=u+2*v;b=n+c
    if c<=u-6*v:
        region=0
        p2=v;p1=(u-6*v-c)//5
    elif 4*c<=4*u+3*v:
        region=1
        p2,r=divmod(2*a-b,9);p1=int(r>=5)
    elif c<=a:
        region=2
        p2,r=divmod(a-c,5);p1=int(r>=3)
    else:
        return 3,6*n+3*v+(c-a)
    p=p1+p2
    assert p2<=v and p<=n
    if region<=1:assert p<=n-c
    else:assert p>=n-c
    h=min(n-p,c);k=(n-p-h)//2;z=(n-p-h)%2
    # h planes coupled to central signs, k planes coupling two remaining
    # block signs, z singletons and c-h planes at a real starting point.
    assert 3*p1+5*p2+h+k+z+c-h<=a
    return region,4*p1+6*p2+6*h+6*k+3*z+3*(c-h)
def packing():
    out=Counter()
    for u,v,c in it.product(range(53),range(45),range(81)):
        values=limiting_values_15(u,v,c)
        j,d=assignment(u,v,c)
        assert min(values)==values[j]
        diff=values[j]//15-d
        assert diff in (0,1)
        out[f'interval{j+1} deficit{diff}']+=1
    return dict(sorted(out.items()))
def prices():
    inside=[]
    for t in range(1,301):
        if t>=3:
            w=max(min(2*j,3+2*(t-j))for j in range(t+1))
            assert 3*w<=4*t
        v=max(max(3+2*min(j,t-j),min(2*j,6+2*(t-j)))for j in range(t+1))
        assert 15*v<=20*t+36
        if t<=7:
            cost=3*((t-1)//2)+2*((t-1)%2)
            assert 3*cost<=4*t
            inside.append(cost)
    for b in range(101):
        for c in range(b+1):
            assert 2*min(b,b-c+1)+3<=3*b-2*c+4
        if b>=3:
            assert 6*(b//2)<=4*(b-1)
    return inside
def rank_mod(rows,p):
    pivots={}
    for x in rows:
        for i in range(len(x)):
            if x[i]%p:
                if i not in pivots:
                    y=pow(x[i],-1,p)
                    pivots[i]=[(v*y)%p for v in x]
                    break
                x=[(v-x[i]*w)%p for v,w in zip(x,pivots[i])]
    return len(pivots)
def punctured():
    # Reduction modulo a prime in which each of 1,...,8 has a square root.
    # Here theta is real up to signs. This tests the affine annihilator
    # calculation in the more general |theta|^2=f version of the argument.
    p=1009
    rootmap={a*a%p:a for a in range(p)}
    assert all(k in rootmap for k in range(1,9))
    ranks=[]
    for seed in range(37):
        rows=[]
        for s in range(1,256):
            point=[s>>i&1 for i in range(8)]
            r=rootmap[sum(point)]
            sign=-1 if ((s*(seed+3))^(s+seed)).bit_count()&1 else 1
            rows.append([r*sign*v for v in point]+[-v for v in point])
        ranks.append(rank_mod(rows,p))
    assert set(ranks)=={16}
    pairs=list(it.combinations(range(8),2))
    main=[]
    for T in it.combinations(range(8),3):
        main.append([int(i in T and j in T)for i,j in pairs])
    assert rank_mod(main,p)==28
    return dict(prime=p,systems=len(ranks),rank=16,incidenceRank=28)
def main():
    if not __debug__:raise RuntimeError("assertions are required")
    rec=dict(arrays=arrays(),rotations=[relation(1),relation(2)],regimes=packing(),
             prices=prices(),punctured=punctured())
    raw=json.dumps(rec,sort_keys=True,indent=2)+'\n'
    path=Path(__file__).resolve().parent/'expected'/'coupled.json'
    assert path.read_text(encoding='utf-8')==raw
    print("PASS",rec['regimes'],rec['punctured'])
    print({k:v for k,v in rec['arrays'].items()if k not in ('x','y')})
if __name__=='__main__':main()
