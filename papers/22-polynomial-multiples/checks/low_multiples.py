"""Independent direct checks for low-weight polynomial multiples.
Run python -B checks/low_multiples.py. The small materialized instances
enumerate every seed. The polynomial-size field sample is checked by roots.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from hashlib import sha256
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

class Field:
    def __init__(self,q):
        self.q=q
        self.p=2 if q==4 else q
        assert q in (2,3,4,5,7)
        self.plus=[[(a^b if q==4 else (a+b)%q)for b in range(q)]for a in range(q)]
        # GF(4) is GF(2)[t]/(t^2+t+1).
        self.times=([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]if q==4
                    else [[(a*b)%q for b in range(q)]for a in range(q)])
        self.neg=[r.index(0)for r in self.plus]
    def dot(self,x,y):
        a=0
        for b,c in zip(x,y):
            a=self.plus[a][self.times[b][c]]
        return a
    def proj(self,k):
        for i in range(k):
            for z in product(range(self.q),repeat=k-i-1):
                yield (0,)*i+(1,)+z
    def masks(self,k):
        for d in range(k):
            for z in product(range(self.q),repeat=d):
                if d==0 or z[-1]:yield (1,)+z
    def coeffs(self,P,Q):
        C=[0]*(len(P)+len(Q)-1)
        for a,u in enumerate(Q):
            if u:
                mul=self.times[u]
                for b,v in enumerate(P):
                    C[a+b]=self.plus[C[a+b]][mul[v]]
        return C
    def trim(self,A):
        i=next(i for i,v in enumerate(A) if v)
        j=next(i for i,v in enumerate(reversed(A)) if v)
        r=self.times[self.times[A[i]].index(1)]
        return [r[v]for v in A[i:len(A)-j]]
    def rank(self,M):
        R=[list(row)for row in M];i=0
        for j in range(len(M[0])):
            p=next((p for p in range(i,len(R)) if R[p][j]),None)
            if p is None:continue
            R[i],R[p]=R[p],R[i]
            mul=self.times[self.times[R[i][j]].index(1)]
            R[i]=[mul[t]for t in R[i]]
            for p in range(i+1,len(R)):
                mul=self.times[self.neg[R[p][j]]]
                R[p]=[self.plus[t][mul[u]] for t,u in zip(R[p],R[i])]
            i+=1
        return i

def mask(x):
    a=x.index(1)
    y=x[a:]
    return y+y[::-1]

def plant(F,G):
    h=len(G[0]);k=2*h
    assert F.rank(G)==h
    B=4*k*(len(G)+1)
    labels=[r for r in G for j in range(2*k)]
    labels.extend([(0,)*h]*(B-len(labels)))
    def seed(v):
        u=v[:k]; y=v[k:]; W=list(u)
        for b in labels:
            W.extend(y)
            W.extend(F.plus[r][F.neg[s]]for r,s in zip(b[::-1],y[::-1]))
            W.extend(u)
        return W
    weights={mask(x):sum(F.dot(g,x)!=0 for g in G)for x in F.proj(h)}
    return k,B,(2*B+1)*k,k+h,seed,weights

def bits(P):
    return int(''.join(map(str,reversed(P))),2)
def binmul(P,Q):
    R=0
    while Q:
        R^=P*(Q&-Q)
        Q&=Q-1
    return R
def gcd(P,Q):
    while Q:
        if P.bit_length()<Q.bit_length():P,Q=Q,P
        if Q:P^=Q<<(P.bit_length()-Q.bit_length())
    return P

def small():
    P=327045081
    S=bin(P)[2:]
    assert S==S[::-1]=='10011011111100100111111011001'
    assert gcd(P,(P&0xaaaaaaaa)>>1)==1
    W={i:binmul(P,i).bit_count()for i in range(1,16)}
    assert [W[q]for q in range(1,16,2)]==[19,14,18,21,10,17,17,16]
    table=[]
    for i,r in enumerate([10,14,16],1):
        K=[q for q,w in W.items()if w<=r]
        assert {i for i in K if i&1}==set([9,3,15][:i])
        assert len(K)==[1,4,5][i-1]
        table.append(dict(limit=r,solutions=K))
    return dict(P=P,weights=[W[q]for q in range(1,16)],thresholds=table)

def direct(q,G,enlarged=True):
    F=Field(q)
    k,B,L,H,seed,weights=plant(F,G)
    S=q**H
    A=S*(q-1)*(L-B)//q
    W=[]
    for v in product(range(q),repeat=H):
        W.extend(seed(v));W.extend([0]*k)
    P=F.trim(W);m=len(P)-1
    thresholds=[A+S*(2*k*t+k) for t in range(len(G)+1)]
    digest=sha256(bytes(P)).hexdigest()
    assert m>k
    def multiply_all(C,k_max):
        if q==2:
            b=bits(C)
            return {t:binmul(b,bits(t)).bit_count() for t in F.masks(k_max)}
        return {t:sum(v!=0 for v in F.coeffs(C,t))for t in F.masks(k_max)}
    D=multiply_all(P,k)
    for mask0,w in D.items():
        goal=(S*(q-1)*(L+len(mask0)-1)//q if mask0 not in weights else
              A+S*(q-1)*(len(mask0)-1)//q+2*S*k*weights[mask0])
        assert w==goal
    assert len(D)==q**(k-1)
    counts=[]
    for t,r in enumerate(thresholds):
        R={c for c,w in D.items() if w<=r}
        assert R=={c for c,w in weights.items() if w<=t}
        counts.append(len(R))
    item=dict(q=q,m=m,G=list(map(list,G)),k=k,samples=S,
              digest=digest,maskCount=len(D),thresholds=thresholds,normalized=counts)
    if enlarged:
        p=F.p
        d=p*(m+k)
        Pc=[0]*(2*d+1)
        for i,v in enumerate(P):
            Pc[p*i]=Pc[2*d-p*i]=v
        Pc[d-1]=Pc[d+1]=1
        poles={1,F.neg[1]}
        for c0 in range(q):
            Pc[d]=c0
            if all(F.dot(Pc,[u if j%2 else 1 for j in range(len(Pc))])for u in poles):break
        else:raise AssertionError("no central choice")
        K=p*(k-1)+1
        assert Pc==Pc[::-1] and Pc[0]==1
        assert [i for i,t in enumerate(Pc) if t and i%p]==[d-1,d+1]
        Wc=multiply_all(Pc,K)
        assert len(Wc)==q**(K-1)
        for t,r in enumerate(thresholds):
            want={tuple(c[i//p] if not i%p else 0 for i in range(p*(len(c)-1)+1))
                  for c,w in weights.items() if w<=t}
            assert {c for c,w in Wc.items() if w<=2*r}==want
        for c,w in Wc.items():
            a=sum(v!=0 for v in F.coeffs(c,[1,c0,1]))
            for i in range(p):
                part=c[i::p]
                if any(part):
                    a+=D[tuple(F.trim(part))]+D[tuple(F.trim(part[::-1]))]
            assert a==w
        item.update(squarefreeDegree=2*d,centralCoefficient=c0,squarefreeMasks=len(Wc),
                     squarefreeDigest=sha256(bytes(Pc)).hexdigest())
    return item

def tensor(F,basis):
    q=F.q
    ell=len(basis[0])
    E=list(product(range(q),repeat=ell))
    B=[[[F.dot(r,u) for r in M]for u in E]for M in basis]
    return [tuple(F.dot(v,Mcol[j])for Mcol in B)for v in E for j in range(len(E))]

def one_wire(F):
    return tensor(F,[[[1,0],[0,0]],[[0,1],[1,1]]])

def AND(q):
    F=Field(q)
    # Symmetric matrices on indices 0,a,b,c with c=a AND b and c=1.
    def matrix(a):
        t,x,y,u,v=a
        return [[t,x,y,t],[x,x,t,u],[y,t,y,v],[t,u,v,t]]
    basis=[matrix([int(i==j)for j in range(5)])for i in range(5)]
    ell=4;N=q**ell
    t=(N-N//q)**2
    category=Counter()
    good=[]
    # Full evaluation rows. Count all columns by whether M*u vanishes.
    for x in F.proj(5):
        M=matrix(x);r=F.rank(M)
        active=sum(any(F.dot(v,b)for b in M) for v in product(range(q),repeat=ell))
        w=active*(N-N//q)
        assert (w<=t)==(r==1)
        if w<=t:good.append(list(x))
        category[r]+=1
    assert good==[[1]*5]
    # Also multiply the actual tensor generator on the binary instance.
    if q==2:
        G=tensor(F,basis)
        assert [list(x)for x in F.proj(5) if sum(F.dot(g,x)for g in G)<=t]==good
    return [q,sorted(map(list,category.items())),good]

@lru_cache(maxsize=None)
def exceptional(g,e):
    assert g
    t=2
    for i in range(e):
        t=binmul(t,t)
        while t.bit_length()>=g.bit_length():
            t^=g<<(t.bit_length()-g.bit_length())
    return gcd(t^2,g).bit_length()-1

def symbol(G):
    # Derive each affine test from the response to zero and to unit vectors.
    F=Field(2)
    k,B,L,H,seed,weights=plant(F,G)
    W=bits(seed([0]*H))
    basis=[bits(seed([int(i==j)for i in range(H)]))^W for j in range(H)]
    e=(16*H*(L+k)).bit_length()
    K=2**e
    S=K*K
    A=S*(L-B)//2
    data=[]
    for Q in F.masks(k):
        q=bits(Q);d=len(Q)-1
        WQ=binmul(W,q)
        images=[binmul(v,q)for v in basis]
        variable=0
        for T in images:variable|=T
        constant=L+d-variable.bit_count()
        assert constant==(B if Q in weights else 0)
        fixed=(WQ&~variable).bit_count()
        assert fixed==(2*k*weights[Q] if Q in weights else 0)
        # Group positions by linear part, then use the number of roots in GF(K).
        groups={0:(1<<(L+d))-1}
        for j,T in enumerate(images):
            more={}
            for g,I in groups.items():
                if I&T:more[g|(1<<j)]=I&T
                if I&~T:more[g]=I&~T
            groups=more
        loss=0
        for g,I in groups.items():
            if not g:continue
            n=exceptional(g,e)
            assert n<=H-1
            loss+=n*(I.bit_count()-2*(WQ&I).bit_count())
        weight=S*fixed+S//2*variable.bit_count()-K//2*loss
        assert abs(K//2*loss)*16<S
        for t in range(len(G)+1):
            threshold=A+S*(2*k*t+k)
            assert (weight<=threshold)==(Q in weights and weights[Q]<=t)
        data.append([q,weight,constant,fixed,loss])
    return dict(k=k,G=list(map(list,G)),length=L,field=K,samples=S,masks=data)

def quadratic_all():
    # For each f:{0,1}^2 -> {0,1}, encode f=1 as one equation
    # on M=(t,x,y;x,x,z;y,z,y). Exhaust the entire linear space.
    F=Field(2)
    def mat(b):
        t,x,y,z=b
        return [[t,x,y],[x,x,z],[y,z,y]]
    results=[]
    for f in range(16):
        a,b,c,d=[(f>>i)&1 for i in range(4)]
        eq=(1^a,a^b,a^c,a^b^c^d)
        candidates=[v for v in product(range(2),repeat=4) if not F.dot(eq,v)]
        directions=[u for u in candidates if u[0]]
        if not directions:
            assert f==0
            results.append([f,0,0]);continue
        basis=[directions[0]]
        for u in candidates:
            if not u[0] and F.rank(basis+[u])>len(basis):basis.append(u)
        G=tensor(F,list(map(mat,basis)))
        got=[]
        for t in F.proj(len(basis)):
            v=tuple(F.dot(c,t)for c in zip(*basis))
            w=sum(F.dot(g,t)for g in G)
            assert (w<=16)==(F.rank(mat(v))==1)
            if w<=16:
                assert t[0]==v[0]==1
                got.append(v[1]+2*v[2])
                assert len(mask(t))==2*len(t)
        assert sorted(got)==[i for i in range(4)if f>>i&1]
        results.append([f,len(basis),len(got)])
    return results

def run():
    binary=[(1,0),(0,1),(0,1)]
    ternary=[(1,0),(0,2),(1,2)]
    raw=[direct(2,binary),direct(2,one_wire(Field(2))),
         direct(3,[(1,),(2,)]),direct(4,[(2,),(3,)]),
         direct(3,ternary,False)]
    return dict(toy=small(),materialized=raw,
                exact=[symbol(binary),symbol([(1,1,1),(0,0,1),(1,0,1),(1,1,0)]),
                       symbol([(1,0,1,0),(0,1,1,0),(0,0,1,1),(1,1,1,0),(1,0,1,1)])],
                gates=[AND(q)for q in [2,3,4,5]],truth=quadratic_all())

if __name__=='__main__':
    R=run()
    path=Path(__file__).resolve().parent/'expected'/'low_multiples.json'
    assert R==json.loads(path.read_text(encoding='utf-8'))
    print('PASS. Polynomial degrees:',[a['m'] for a in R['materialized']],
        'squarefree masks:',sum(a.get('squarefreeMasks',0) for a in R['materialized']),
        'symbolic masks:',sum(len(t['masks']) for t in R['exact']),
        'truth tables:',len(R['truth']))
