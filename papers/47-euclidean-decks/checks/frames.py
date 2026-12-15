"""Exact, illustrative checks for ACR-D01. Python 3.10+ standard library."""
from itertools import product, permutations, combinations
from math import comb, gcd, prod
from fractions import Fraction as F
from functools import lru_cache

def multiindices(n,t):
    if not n:
        yield ()
        return
    for i in range(t+1):
        for tail in multiindices(n-1,t-i):
            yield (i,)+tail

def binary_jets(n,B,t):
    # Test surjectivity directly by the multinomial expansion at each point.
    J=list(multiindices(n,t))
    d=2*t+len(B).bit_length()-1
    rows={}
    for e in multiindices(n,d):
        mask=0
        for b in B:
            for a in J:
                mask=(mask<<1)|int(all((r & u)==r and (coord or r==u)
                       for u,r,coord in zip(e,a,b)))
        while mask:
            k=mask.bit_length()-1
            if k not in rows:
                rows[k]=mask
                break
            mask^=rows[k]
        if len(rows)==len(J)*len(B):break
    assert len(rows)==len(J)*len(B)
    return len(rows)

def jets():
    cases=total=0
    for m in range(1,4):
        pts=list(product(range(2),repeat=m))
        for size in range(1,len(pts)+1):
            for B in combinations(pts,size):
                for t in (0,1,2):
                    cases+=1
                    total+=binary_jets(m,B,t)
    for m,t in [(4,2),(3,4)]:
        B=list(product(range(2),repeat=m))
        cases+=1
        total+=binary_jets(m,B,t)
    print("Binary jet spaces:",cases,"onto, total target dimensions",total)

def branches(W):
    if len(W)<2:return (),0
    d=next(iter(W))
    W=[tuple(a-b for a,b in zip(x,d)) for x in W]
    while all(not (a&1) for x in W for a in x):
        W=[tuple(a//2 for a in x) for x in W]
    parts={}
    for x in W:
        k=tuple(a%2 for a in x)
        parts.setdefault(k,[]).append(tuple(a//2 for a in x))
    q=len(parts)
    assert q>1
    assert len(set(map(len,parts.values())))==1
    results={branches(S) for S in parts.values()}
    assert len(results)==1
    tail,cost=results.pop()
    return (q,)+tail,q.bit_length()-1+2*cost

def interpolate(W,limit,p=1009):
    # A full-rank modular minor proves the corresponding rational lower
    # bound on evaluation rank, hence surjectivity over Q.
    n=len(W)
    assert len(set(tuple(x%p for x in v) for v in W))==n
    cols=list(zip(*W))
    rows={}
    def add(v):
        v=list(v)
        for i,x in enumerate(v):
            if not x:continue
            if i in rows:
                R=rows[i]
                for j in range(i,n):v[j]=(v[j]-x*R[j])%p
            else:
                c=pow(x,-1,p)
                w=tuple((c*a)%p for a in v)
                rows[i]=w
                return w
    front=[add([1]*n)]
    for k in range(1,limit+1):
        more=[]
        for y in front:
            for z in cols:
                w=add([(a*b)%p for a,b in zip(y,z)])
                if w:
                    more.append(w)
                    if len(rows)==n:return k
        front=more
    raise AssertionError("did not get full rank")

def orbits():
    for seed in [(0,1,2,4),(0,2,4,16,32),(2,2,6,6,18,18),
                 (4,8,12,16,20)]:
        W=sorted(set(permutations(seed)))
        tree,b=branches(W)
        k=interpolate(W,b)
        print("Sn orbit",seed,"size",len(W),"splits",tree,"bound",b,
              "full rank mod 1009 by degree",k)
    for q in [11,13,31]:
        name=tuple((i**3+5*i+4)%23 for i in range(q))
        W=[name[i:]+name[:i] for i in range(q)]
        tree,b=branches(W)
        assert tree==(q,)
        print("cyclic orbit size",q,"bound",b,"full rank mod 1009 by degree",interpolate(W,b))

def cyclic():
    count=0
    for m in range(1,257):
        U=[i for i in range(m) if gcd(i,m)==1]
        P={(i+j)%m for i in U for j in U}
        assert P=={(2*i)%m for i in range(m)}
        assert P|{(i+U[0])%m for i in P}==set(range(m))
        count+=m
    print("cyclic moduli 1..256, residues covered by unit words:",count)
    # Two independently tagged subsets. Group patterns by differences
    # plus absolute tag assignments and check that equal vectors do
    # not merge distinct rotation classes.
    for m in (4,5):
        seen={}
        for word in product(range(4),repeat=m):
            pts=[(i,k) for i,v in enumerate(word) for k in (0,1) if v&(1<<k)]
            patterns={}
            for size in range(1,min(6,len(pts))+1):
                for J in combinations(pts,size):
                    key=min(tuple(sorted(((i-j)%m,k) for i,k in J)) for j,_ in J)
                    patterns[key]=patterns.get(key,0)+1
            key=tuple(sorted(patterns.items()))
            rep=min(word[i:]+word[:i] for i in range(m))
            assert seen.setdefault(key,rep)==rep
        print("two binary tags on cyclic order",m,"lists",4**m,
              "distinct orbits and through-six signatures",len(seen))

# Real Q(sqrt(2)) as pairs a + b sqrt(2).
z,o,h=(F(0),F(0)),(F(1),F(0)),(F(0),F(1,2))
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
@lru_cache(None)
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def dot(x,y):
    s=z
    for a,b in zip(x,y):s=plus(s,mul(a,b))
    return s
def minus(x):return tuple(neg(a) for a in x)
def cross(x,y):
    return tuple(plus(mul(x[i-2],y[i-1]),neg(mul(x[i-1],y[i-2]))) for i in range(3))
def det(B):return dot(B[0],cross(B[1],B[2]))
def transform(A,x):return tuple(dot(row,x) for row in zip(*A))
def compose(A,B):return tuple(transform(A,x) for x in B)
def val(t):
    def v2(n):return (n&-n).bit_length()-1
    def w2(a):return v2(a.numerator)-v2(a.denominator) if a else 10**6
    return min(2*w2(t[0]),2*w2(t[1])+1)
I=((o,z,z),(z,o,z),(z,z,o))
RX=(I[0],(z,h,h),(z,neg(h),h))
RZ=((h,h,z),(neg(h),h,z),I[2])
def inverse(A):return tuple(zip(*A))

def lattice(pts,L):
    S=set()
    for u,v in permutations(pts,2):
        if dot(u,v)==z:
            w=cross(u,v)
            S.update([(u,v,w),(u,v,minus(w))])
    assert I in S and RX in S and RZ in S
    assert all(compose(inverse(A),A)==I for A in S)
    # Columns must generate the lattice. Start at the identity and
    # replace one column whenever this strictly lowers the valuation.
    take={c:M for M in sorted(S) for c in M}
    B=I
    def changed(B):
        for c in take:
            for i in range(3):yield B[:i]+(c,)+B[i+1:]
    while True:
        C=min(changed(B),key=lambda A:val(det(A)))
        if val(det(C))>=val(det(B)):break
        B=C
    # Cramer's rule checks all coefficients integral.
    level=val(det(B))
    def contains(x):
        return all(val(det(B[:i]+(x,)+B[i+1:]))>=level for i in range(3))
    assert all(contains(c) for c in take)
    D={take[c] for c in B}|{I}
    U={c for A in D for c in A[:2]}
    T={A for A in S if all(transform(A,x) in pts for x in U)}
    assert I in T and len(U)<=8
    assert T=={A for A in S if all(compose(A,b) in S for b in D)}
    assert all(all(contains(transform(A,x)) for x in B) for A in T)
    H={I}
    todo=[I]
    while todo:
        Y=todo.pop()
        for A in T:
            R=compose(A,Y)
            if R not in H:
                H.add(R)
                todo.append(R)
                assert len(H)<=5000
    print("e=3 L=",L,"points",len(pts),"placements",len(S),
          "lattice determinant valuation",level,"chosen frames",len(D),
          "anchor sites",len(U),"remaining placements",len(T),
          "order of generated finite group",len(H))

def spatial():
    R=compose(RX,RZ)
    assert plus(plus(R[0][0],R[1][1]),R[2][2])==(F(1,2),F(1))
    X=set(I)|{minus(x) for x in I}
    for L in range(1,4):
        X=X|{transform(A,x) for A in (RX,RZ,inverse(RX),inverse(RZ)) for x in X}
        assert all(dot(v,v)==o and minus(v) in X for v in X)
        lattice(X,L)

if __name__=="__main__":
    if not __debug__:raise RuntimeError("checks require assertions")
    jets()
    orbits()
    cyclic()
    spatial()
    print("PASS. Finite examples only.")
