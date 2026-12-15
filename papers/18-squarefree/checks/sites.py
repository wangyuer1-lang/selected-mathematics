"""Exact coefficient tests and direct subset matrices for R6 and S5.
Pure Python 3.10+. The optional --write flag creates the local certificate.
"""
from pathlib import Path
from itertools import combinations, product
from math import comb, gcd
from fractions import Fraction
from collections import defaultdict
from hashlib import sha256
import json, sys

def nc(items):
    if not items:
        yield ()
        return
    for j in range(1,len(items),2):
        for u in nc(items[1:j]):
            for v in nc(items[j+1:]):
                yield ((items[0],items[j]),)+u+v

def matching_rows(n):
    rows=[]
    for M in nc(tuple(range(n))):
        v={}
        for bits in product((0,1),repeat=n//2):
            I=sum(1<<e[b] for b,e in zip(bits,M))
            v[I]=(-1)**sum(bits)
        rows.append(v)
    return rows

# Integer polynomial, exponent vector -> coefficient. No reductions.
def acc(p,q,k=1):
    for J,x in q.items():
        z=p.get(J,0)+x*k
        if z:p[J]=z
        else:p.pop(J,None)
    return p

def mul(p,q):
    v=defaultdict(int)
    for I,x in p.items():
        for J,y in q.items():
            v[tuple(a+b for a,b in zip(I,J))]+=x*y
    return {I:x for I,x in v.items() if x}
def prod(a,*rest):
    for b in rest:a=mul(a,b)
    return a

def determinant(A,n):
    a=len(A)
    P={0:{(0,)*n:1}}
    for J in range(1,1<<a):
        k=J.bit_count()
        Q=P[J]={}
        for j in range(a):
            if J>>j&1:
                r=(J%(1<<j)).bit_count()+1
                acc(Q,mul(P[J^(1<<j)],A[k-1][j]),(-1)**(k+r))
    return P[(1<<a)-1]

def gramtest(n):
    T=matching_rows(n)
    Z=[tuple(I>>i&1 for i in range(n))for I in range(1<<n)]
    E=[{v:1 for v in Z if sum(v)==j}for j in range(n+1)]
    A=[[{Z[I]:x*w[I] for I,x in v.items() if I in w}for v in T]for w in T]
    V=determinant(A,n)
    if n==2:R=E[1]
    elif n==4:R=acc(mul(E[1],E[3]),E[4],-4)
    else:
        _,a,b,c,d,e,f=E
        R={}
        acc(R,prod(a,a,a,f,f),12)
        acc(R,prod(a,a,b,e,f),-4)
        acc(R,prod(a,a,c,e,e))
        acc(R,prod(a,d,e,e),-4)
        acc(R,prod(e,e,e),12)
    assert R==V
    return dict(sites=n,order=len(T),coefficients=len(V),
                digest=sha256(repr(sorted(V.items())).encode()).hexdigest())

# Pairs encode a+b*sqrt(3).
zero=(0,0)
one=(1,0)
q=(-2,1)
r=(-2,-1)
def add(x,y):
    return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def times(x,y):
    return x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0]

# Sparse squarefree polynomials with coefficients in Z[sqrt(3)][a,b].
# A key (mask,i,j) denotes x_mask * a^i * b^j.
def collect(P,T,sign=1):
    for key,x in T.items():
        y=add(P.get(key,zero),x if sign==1 else neg(x))
        if y==zero:P.pop(key,None)
        else:P[key]=y
    return P

def join(P,Q):
    ans={}
    for (I,i,j),x in P.items():
        for (J,u,v),y in Q.items():
            if not I&J:collect(ans,{(I|J,i+u,j+v):times(x,y)})
    return ans

def core(V=None):
    if V is None:
        weights=[one,one,one,q,r,None]
        ix=range(6)
    else:ix,weights=V
    X={(1<<h,0,0):one for h in ix[:3]}
    B={(1<<h,0,0):one for h in ix[3:5]}
    C={(1<<h,0,0):weights[h]for h in ix[3:5]}
    y=ix[-1]
    if V is None:
        B[1<<y,1,0]=one
        C[1<<y,0,1]=one
    else:
        B[1<<y,0,0]=one
        C[1<<y,0,0]=weights[y]
    g=join(X,X)
    collect(g,join(X,B),-1)
    collect(g,join(X,C),-1)
    for U,W in ((B,B),(B,C),(C,C)):
        collect(g,join(U,W))
    assert g[(1<<ix[0])|(1<<ix[1]),0,0]==(2,0)
    assert not join(join(collect(dict(X),B),collect(dict(X),C)),g)
    return g

def deletions():
    weights=[one]*5+[q]*3+[r]*3
    data=[]
    for d in range(11):
        rest=[i for i in range(11)if i!=d]
        groups=[[i for i in rest if weights[i]==w]for w in (one,q,r)]
        extra=groups[(one,q,r).index(weights[d])].pop()
        ix=groups[0][:3]+[groups[1][0],groups[2][0],extra]
        g=core((ix,weights))
        pairs=[]
        for J,j in zip(groups,(3,1,1)):
            for i,h in zip(J[j::2],J[j+1::2]):
                pairs.append((i+1,h+1))
                g=join(g,{(1<<i,0,0):one,(1<<h,0,0):neg(one)})
        assert len(pairs)==2 and g and all(I.bit_count()==4 and not(I>>d&1) for I,i,j in g)
        # Recompute all subset reports independently of the polynomial identity.
        n=0
        for S in combinations(rest,6):
            I=sum(1<<i for i in S)
            t=zero
            for i,j in combinations(S,2):
                J=I^(1<<i)^(1<<j)
                t=add(t,times(add(weights[i],weights[j]),g.get((J,0,0),zero)))
            assert t==zero
            n+=1
        assert n==210
        data.append(dict(deleted=d+1,pairs=pairs,extra=extra+1,core=[i+1 for i in ix],
                         nonzeros=len(g),reports=n))
    return data

def legendres():
    out=[]
    for d in range(1,22):
        a=[(-1)**i*comb(d,i)*comb(d+i,i) for i in range(d+1)]
        assert a[0]==1
        assert all(sum(Fraction(x,j+i+1) for i,x in enumerate(a))==0 for j in range(d))
        assert sum(Fraction(x,d+i+1)for i,x in enumerate(a))
        out.append(dict(d=d,ascending=a,orthogonal_moments=d))
    return out

def qrank(rows,omega=False):
    """Ranks over Q or Q[omega], via restriction of scalars."""
    piv={}
    for row in rows:
        pack=(dict(row),)
        if omega:
            pack=({j:y for i,(b,c)in row.items() for j,y in ((2*i,b),(2*i+1,-c)) if y},
                  {j:y for i,(b,c)in row.items() for j,y in ((2*i,c),(2*i+1,b-c)) if y})
        for v in pack:
            while v:
                j=min(v)
                if j not in piv:
                    piv[j]=v
                    break
                p=piv[j];b=v[j];a=p[j]
                v={k:a*x for k,x in v.items()}
                for i,x in p.items():
                    r=v.get(i,0)-b*x
                    if r:v[i]=r
                    else:v.pop(i,None)
                g=gcd(*v.values())
                if g>1:v={k:w//g for k,w in v.items()}
    if omega:assert len(piv)%2==0
    return len(piv)//(1+omega)

def pair_rank(labels,omega=False):
    n=len(labels);k=n//2-1
    cols={sum(1<<i for i in J):j for j,J in enumerate(combinations(range(n),k))}
    def gen():
        for I in combinations(range(n),k+2):
            v={}
            M=sum(1<<i for i in I)
            for i,j in combinations(I,2):
                p=add(labels[i],labels[j])if omega else labels[i]+labels[j]
                if p!=(zero if omega else 0):v[cols[M^(1<<i)^(1<<j)]]=p
            yield v
    return qrank(gen(),omega)

def delta(n,j):
    return comb(n,j)-(comb(n,j-1)if j else 0)

def loss(m,r,order):
    return sum(delta(r,(r-s)//2)*delta(2*m-r,(2*m-r-s)//2)
               for s in range(r%2,min(r,2*m-r)+1,2)if order>1 and (s+1)%order==0)

def test_labels():
    details=[]
    for m in range(1,6):
        for r0 in range(m+1):
            for a,b,order in [(1,-1,2),(1,3,0),(one,(0,1),3)]:
                j=comb(2*m,m-1)-pair_rank([a]*r0+[b]*(2*m-r0),order==3)
                assert j==loss(m,r0,order)
                details.append(dict(m=m,first=r0,order=order,loss=j))
    assert loss(5,4,3)==27 and loss(5,5,3)==1
    checks=0
    for m in range(1,26):
        for order in range(2,14):
            L=[loss(m,r0,order)>0 for r0 in range(2*m+1)]
            for a in range(1,2*m+1):
                for b in range(2*m+1-a,2*m+1):
                    bad=all(L[2*m-b:a+1])
                    assert bad==(order%2==1 and max(a,b)<=2*m-2*order+2)
                    checks+=1
    return details,checks

def main():
    if not __debug__:raise RuntimeError("enable assertions")
    G=core()
    proj={key:x for key,x in G.items()if not key[0]&32}
    assert proj and all(i==j==0 for _,i,j in proj)
    A=[gramtest(n)for n in (2,4,6)]
    print("determinant coefficients",A,flush=True)
    D=deletions()
    V=legendres()
    labels,checks=test_labels()
    out=dict(determinants=A,quadratic=[[I,i,j,*w]for (I,i,j),w in sorted(G.items())],
             deletions=D,legendre=V,twoLabels=labels,intervalChecks=checks)
    p=Path(__file__).resolve().parent/'expected'/'sites.json'
    s=json.dumps(out,sort_keys=True,indent=2)+'\n'
    assert p.read_text(encoding='utf-8')==s
    print('PASS',len(proj),'old monomials,',sum(t['reports']for t in D),
          'reports,',len(V),'Legendre cases,',len(labels),'exact ranks,',checks,'intervals')
if __name__=='__main__':main()
