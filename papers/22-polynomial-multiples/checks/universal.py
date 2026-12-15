"""Certificates for the universal reconstruction note. No external dependencies.
Polynomial sizes are theoretical. The large sample is checked by exact root
counts without allocating its concatenated word. Compact checks are separate.
"""
from itertools import product
from collections import Counter
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")

def mul(a,b):
    r=0
    while b:
        r^=a*(b&-b)
        b&=b-1
    return r

def div(a,b):
    q=0
    assert b
    while a.bit_length()>=b.bit_length():
        d=a.bit_length()-b.bit_length()
        q^=1<<d
        a^=b<<d
    return q,a

def gcd(a,b):
    while b:
        a,b=b,div(a,b)[1]
    return a

def roots(g,e):
    # gcd(g(t),t^(2^e)-t) is squarefree and split over GF(2^e).
    assert g
    x=2
    for i in range(e):
        x=div(mul(x,x),g)[1]
    return gcd(g,x^2)

def symbolic(k,U,V):
    assert not set(U)&set(V)
    plan=U+V
    assert len(plan)==len(set(plan)) and all(q%2 and 0<q<2**k for q in plan)
    tags=[q for q in plan for i in range(q.bit_length()+2*(q in U))]
    L=4*k*(len(tags)+2)
    marks={4*k*i:q for i,q in enumerate(tags,1)}
    W=[];H=0
    for j in range(L):
        if j in marks:
            q=marks[j]
            a=0
            for i in range(1,q.bit_length()):
                if q>>i&1:a^=W[j-i]
        else:
            a=1<<H;H+=1
        W.append(a)
    def forms(q):
        R=[0]*(L+q.bit_length()-1)
        for i in range(q.bit_length()):
            if q>>i&1:
                for j,w in enumerate(W):R[j+i]^=w
        return R
    selected=[t for q in plan for t in forms(q) if t]
    assert H==L-len(tags)
    D=2*(L+k)
    e=(H*(len(selected)+D)).bit_length()
    Z=1
    for g in set(selected):
        r=roots(g,e)
        Z=mul(Z,div(r,gcd(Z,r))[0])
    K=1<<e
    B=K-(Z.bit_length()-1)
    assert B>H*D
    C=B*(K//2)
    R=C*(L-1)
    data=[]
    cache={}
    for q in range(1,2**k,2):
        rows=forms(q)
        assert rows.count(0)==tags.count(q)
        loss=0
        for g in rows:
            if not g:continue
            if g not in cache:
                t=roots(g,e)
                cache[g]=t.bit_length()-gcd(Z,t).bit_length()
                assert 0<=cache[g]<H
            loss+=cache[g]
        weight=C*(len(rows)-rows.count(0))-loss*(K//2)
        if q in U: assert weight==R-2*C
        elif q in V: assert weight==R
        else: assert weight>R
        data.append([q,weight,loss])
    return dict(k=k,ordered=U,histogram=V,seed=L,dimension=H,field=K,
                rootsDeleted=K-B,samples=K*B,r=R,masks=data)

def compact(p,k,U,V):
    # Last-variable greedy projection. Enumerate every mask for small k.
    masks=[(1,)+a for d in range(k) for a in product(range(p),repeat=d)
           if d==0 or a[-1]!=0]
    assert set(U+V)<=set(masks) and len(set(U+V))==len(U)+len(V)
    tags=[q for q in U+V for j in range(len(q)+2*(q in U))]
    L=4*k*(len(tags)+2)
    marks={4*k*i:q for i,q in enumerate(tags,1)}
    W=[]
    for j in range(L):
        if j in marks:
            W.append({j-i:-c%p for i,c in enumerate(marks[j]) if i and c})
        else:W.append({j:1})
    pools={j:set()for j in range(L)if j not in marks}
    for q in masks:
        zero=[]
        for a in range(L+len(q)-1):
            row=Counter()
            for i,c in enumerate(q):
                if c and 0<=a-i<L:
                    for j,b in W[a-i].items():row[j]+=c*b
            f=tuple(sorted((j,c%p) for j,c in row.items() if c%p))
            if f:pools[f[-1][0]].add(f)
            else:zero.append(a)
        assert zero==[j for j,t in marks.items() if t==q]
    cap=max(map(len,pools.values()))
    assert cap<=2*k*p**(k-1)
    d=1
    while p**d<=cap:d+=1
    vectors=list(product(range(p),repeat=d))
    rows={}
    for j,forms in pools.items():
        bad=set()
        for f in forms:
            a=pow(f[-1][1],-1,p)
            bad.add(tuple(-a*sum(c*rows[i][l]for i,c in f[:-1])%p for l in range(d)))
        rows[j]=next(v for v in vectors if v not in bad)
    P=[]
    for v in vectors:
        vals={j:sum(x*y for x,y in zip(v,t))%p for j,t in rows.items()}
        P.extend(sum(c*vals[j]for j,c in row.items())%p for row in W)
        P.extend([0]*k)
    a=next(i for i,t in enumerate(P) if t)
    b=next(i for i,t in enumerate(reversed(P)) if t)
    P=P[a:len(P)-b]
    P=[t*pow(P[-1],-1,p)%p for t in P]
    C=p**(d-1)*(p-1)
    r=C*(L-1)
    hist=Counter()
    for q in masks:
        T=[0]*(len(P)+len(q)-1)
        for i,c in enumerate(q):
            if c:
                for j,b in enumerate(P):T[i+j]+=c*b
        w=sum(a%p!=0 for a in T)
        assert w==C*(L+len(q)-1-tags.count(q))
        hist[w]+=1
    import hashlib
    return dict(field=p,k=k,degree=len(P)-1,dimension=d,r=r,
        ordered=list(map(list,U)),histogram=list(map(list,V)),
        sha256=hashlib.sha256(bytes(P)).hexdigest(),spectrum=sorted(map(list,hist.items())))

def small():
    P=140531
    weights=[mul(P,q).bit_count()for q in range(1,64,2)]
    assert [i for i in range(18) if P>>i&1]==[0,1,4,5,6,7,10,13,17]
    assert [(q,w)for q,w in zip(range(1,64,2),weights)if w<=9]==[(1,9),(19,7),(63,8)]
    def pack(bits):
        return sum(t<<i for i,t in enumerate(bits))
    def label(x,y,z):
        return pack([x,y,z,y,x^y,y^z])
    def bits(i,k=6):return ''.join(str((i>>j)&1)for j in range(k))
    def report(s,l):
        R=[]
        for q,w in zip(range(1,64,2),weights):
            if w>l:continue
            v=[(s&(q<<i)).bit_count()%2 for i in range(7-q.bit_length())]
            R.append(v if w<l else sum(v))
        return R
    table={}
    inputs=list(product(range(2),repeat=3))
    count=0
    for x,y,z in inputs:
        a=label(x,y,z)
        assert a.bit_count()==2*((x or y)+(y or z))
        for l in range(4,12):
            got=[s for s in range(64) if report(a,l)==report(s,l)]
            if l==8:assert set(got)=={label(*t)for t in inputs}
            if l==9:assert set(got)=={label(*t)for t in inputs if label(*t).bit_count()==a.bit_count()}
            if l>=10:assert got==[a]
            count+=64
            if (x,y,z)==(0,1,0):table[str(l)]=[bits(s)for s in got]
    return dict(P=P,weights=weights,reference='010111',fibres=table,tests=count)

def local():
    result=[]
    for p in (2,3,5):
        for e in range(1,4):
            tuples=list(product(range(p),repeat=e))
            for a in tuples:
                hist=Counter(sum(u*v for u,v in zip(a,b))%p for b in tuples if any(b))
                if not any(a):assert hist=={0:p**e-1}
                else:
                    assert hist[0]==p**(e-1)-1
                    assert all(hist[t]==p**(e-1) for t in range(1,p))
            result.append([p,e,len(tuples)])
    # All binary truth tables on three inputs, padded with one output bit.
    Z=list(product(range(2),repeat=3))
    hats=[tuple(((x&v).bit_count()&1)for v in range(1,16)) for x in range(16)]
    for F in range(256):
        bad=[j+8*(1-((F>>j)&1)) for j in range(8)]
        for y in range(2):
            got=[x for x in range(8) if sum(sum(hats[(x+8*y)^a])for a in bad)==64]
            assert got==[x for x in range(len(Z))if (F>>x)&1==y]
    return dict(affineTests=result,truthTables=256)

def run():
    return dict(example=small(),local=local(),
                full=[compact(2,6,[(1,1,0,0,1),(1,)*6],[(1,)]),
                      compact(3,3,[(1,0,1)],[(1,),(1,2)])],
                samples=[symbolic(3,[5],[1]),symbolic(4,[9,13],[1,3]),
                         symbolic(5,[17,15],[3,11])])

if __name__=='__main__':
    R=run()
    path=Path(__file__).resolve().parent/'expected'/'universal.json'
    assert R==json.loads(path.read_text(encoding='utf-8'))
    print('PASS. Small fibres:',[len(v)for v in R['example']['fibres'].values()],
          'direct degrees:',[v['degree']for v in R['full']],
          'sample sizes:',[v['samples']for v in R['samples']])
