"""Finite arithmetic for the gap theorem and projection-only searches. Python 3.10+."""
from collections import defaultdict
from itertools import product
from math import gcd
import platform
from functools import lru_cache
from fractions import Fraction as Q
@lru_cache(None)
def U(h,s):
    return int(2**min(h,s)*Q(3,2)**max(h-s,0))
@lru_cache(None)
def C(h,s):
    assert h>=1 and s>=1
    if h<=s+1: return 2**(h-1)+1
    a=3*max(C(h-1,s),U(h-2,s))//2
    for L in range(1,s):
        p=h-L-1
        A=C(p,s-L)
        a=max(a,min(2**L*A+U(p-1,s),
                    (2**L-1)*A+C(h-L,s)))
    return min(a,U(h,s),2**(h-1)+1)
def B(h,s):
    d=h-s-1
    return Q(2)**s*Q(3,2)**d+Q(2)**d

def verify_bounds():
    def D(i,j):
        k=max(i-j,0)
        return 2**min(i,j)*3**k//(2**k)
    c={}
    totals=[0]*17
    ties=[]
    checks=0
    for h in range(1,33):
        for s in range(1,17):
            if h<=s+1:
                c[h,s]=2**(h-1)+1
                assert c[h,s]==C(h,s)
                continue
            v=3*max(c[h-1,s],D(h-2,s))//2
            for L in range(1,s):
                p=h-L-1
                a=c[p,s-L]
                u=2**L*a+D(p-1,s)
                r=(2**L-1)*a+c[h-L,s]
                w=min(u,r)
                v=max(v,w)
                if s+3<=h<=2*s and L>=2 and w>=B(h,s):
                    entry=(s,h-s-1,L,a,u,r)
                    print('possible tie (s,d,L,a,first,second)',entry)
                    ties.append(entry)
                    if h-s-1>=3:
                        assert r==B(h,s) and c[h-L,s]==B(h-L,s)
            c[h,s]=min(v,D(h,s),2**(h-1)+1)
            assert c[h,s]==C(h,s)
            if h<=2*s:
                d=h-s-1
                assert c[h,s]==2**(s-d)*3**d+2**d==B(h,s)
                checks+=1
                totals[s]+=c[h,s]
    assert checks==120 and len(c)==512
    assert ties==[(4,2,2,8,40,41),(4,3,2,12,64,62),
                  (5,3,2,22,120,116),(5,4,2,34,184,178)]
    print('two implementations agree on',len(c),'entries;',checks,'sharp values')
    print('checksums s=2 through 16:',totals[2:])
    # Verify upward rounding without evaluating square roots.
    for L,P,I,K in [(2,840,630,1200),(3,782,587,1622),(4,732,549,2277)]:
        P,I,K=(Q(x,1000) for x in (P,I,K))
        a=Q(2,3)**L
        b=Q(2,3)*(1-Q(1,2)**L)
        assert P>=Q(8,9)*(a+b) and I>=Q(2,3)*(a+b)
        x=a*a*Q(3,4)**L
        y=b*b*3*Q(2)**(L-2)
        assert K*K>x+y and (K*K-x-y)**2>=4*x*y
        assert I+(K-1)*(P-Q(2,3))<Q(2,3)
        assert I+K*Q(23,1000)<Q(2,3)
    assert Q(2,3)**17/2<Q(23,1000)**2
    assert Q(16,27)+Q(2,3)**7 < Q(2,3)
    print('rational certificates for all rounded coefficients passed')

def faces(x):
    return tuple((j,x[:j]+x[j+1:]) for j in range(len(x)))

def indices(z):
    while z:
        b = z & -z
        yield b.bit_length()-1
        z ^= b

def rank(rows):
    """Rational rank via fraction-free elimination."""
    base = {}
    for row in rows:
        a = list(row)
        while any(a):
            j = next(i for i,x in enumerate(a) if x)
            if j not in base:
                base[j] = a
                break
            b = base[j]
            a = [b[j]*x-a[j]*y for x,y in zip(a,b)]
            g = gcd(*a)
            if g>1:a = [x//g for x in a]
    return len(base)

def complete(X):
    E = set(e for x in X for e in faces(x))
    assert len(E)==len(X)*len(next(iter(X)))
    index = {e:j for j,e in enumerate(sorted(E))}
    labels = sorted({x[0] for x in X})
    candidates = sorted({(a,)+y for a in labels for j,y in E if j==0
                         and all(e in E for e in faces((a,)+y))})
    mask = [sum(1<<index[e] for e in faces(x)) for x in candidates]
    on = [0]*len(E)
    for k,z in enumerate(mask):
        for i in indices(z):on[i]|=1<<k
    blocked=[]
    for z in mask:
        conflict=0
        for i in indices(z):conflict|=on[i]
        blocked.append(conflict)
    def visit(left,free,chosen):
        if not left:
            yield frozenset(candidates[k] for k in indices(chosen))
            return
        avail = None
        for i in indices(left):
            b = on[i]&free
            if avail is None or b.bit_count()<avail.bit_count():
                avail = b
                if avail.bit_count()<2:break
        for k in indices(avail):
            yield from visit(left^mask[k],free & ~blocked[k],chosen|(1<<k))
    F = list(visit((1<<len(E))-1,(1<<len(candidates))-1,0))
    assert X in F and len(set(F))==len(F)
    return F


def construction(r,t,d):
    s=t-d
    m=max(s,2)
    base=[(a,)+v for a in (0,1) for v in product(range(m),repeat=r-1) if sum(v)%m==a]
    rev=[(1-w[0],)+w[1:] for w in base]
    boxes=[]
    def add_box(w):
        f=m+len(boxes)
        corners=[tuple(f if (i>>j)&1 else a for j,a in enumerate(w)) for i in range(1<<r)]
        even=frozenset(corners[i] for i in range(1,1<<r) if i.bit_count()%2==0)
        odd=frozenset(corners[i] for i in range(1,1<<r) if i.bit_count()%2==1)
        boxes.append((w,even,odd))
        return corners[6]
    next_corners=[add_box(w) for w in base[:s]]
    assert all(w[0]==0 for w in base[:s])
    for w in next_corners[:d]:add_box(w)
    def image(bits):
        rows=set(rev if bits[0] else base)
        for u,(w,e,o) in zip(bits[1:],boxes):
            if u:
                rows.remove(w)
                rows.update(o)
            else:rows.update(e)
        return frozenset(rows)
    def independent(b):
        return all(not (b[0] and b[i]) for i in range(1,s+1)) and all(
            not (b[i] and b[s+i]) for i in range(1,d+1))
    target={b:image(b) for b in product((0,1),repeat=t+1) if independent(b)}
    origin=(0,)*(t+1)
    X=target[origin]
    assert len(X)==2*m**(r-2)+(2**(r-1)-1)*t
    # Search receives only the prescribed table and computes candidate rows from projections.
    F=complete(X)
    assert len(F)==len(target)==2**(s-d)*3**d+2**d
    assert set(F)==set(target.values())
    assert not frozenset.intersection(*F)
    V=sorted(frozenset.union(*F))
    P=defaultdict(set)
    for w in V:
        for e in faces(w):P[e].add(w)
    assert all(len(v) in (2,3) for v in P.values())
    assert all(sum(len(v)==3 for (j,_),v in P.items() if j==i)==t for i in range(r))
    reached={V[0]}
    todo=[V[0]]
    while todo:
        for e in faces(todo.pop()):
            todo.extend(P[e]-reached)
            reached.update(P[e])
    assert reached==set(V)
    # Check the affine map on all independent-set vertices, via its columns.
    basis=[target[tuple(int(i==j) for i in range(t+1))] for j in range(t+1)]
    cols=[[int(w in v)-int(w in X) for w in V] for v in basis]
    assert rank(cols)==t+1
    for b,S in target.items():
        inds=[i for i,bit in enumerate(b) if bit]
        assert all(int(w in S)-int(w in X)==sum(cols[i][j] for i in inds) for j,w in enumerate(V))
    print(r,t,d,s,len(X),len(V),len(F),t+1)

if __name__=='__main__':
    assert __debug__
    print('Python',platform.python_version())
    verify_bounds()
    print('r t d s rows possible solutions affine_dimension')
    for t in range(1,11):
        for d in range((t-1)//2+1):
            construction(3,t,d)
    for args in ((4,3,1),(4,5,2),(4,6,2),(5,3,1),(5,5,2),(6,3,1)):
        construction(*args)
    print('All checks passed.')
