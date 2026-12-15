"""Integer upper certificates for the finite inequalities in ACR-A10.

All computed bounds are rounded upward, on the grid 2**-64. No floating
point arithmetic is used anywhere in this program.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb

BITS = 64
D = 1 << BITS

def root(x,h):
    """Least integer >= x**(1/h), for x>=0, h>=1."""
    if x<2 or h==1: return x
    y = 1 << ((x.bit_length()+h-1)//h)
    if h>35:
        lo = y//2
        while lo+1<y:
            z = (lo+y)//2
            if z**h<x: lo=z
            else: y=z
    else:
        while True:
            z = ((h-1)*y+x//(y**(h-1)))//h
            if z>=y: break
            y=z
        if y**h<x: y+=1
    assert (y-1)**h < x <= y**h
    return y

@lru_cache(None)
def up(e):
    """Ceiling of D*2**e for rational e."""
    r = F(e) + BITS
    if r<=0: return 1
    return root(1<<r.numerator,r.denominator)

def mul(x,y):
    return (x*y+D-1)//D

@lru_cache(None)
def multinomials(h):
    k = h//2
    assert 2*k==h and k>0
    T = [[] for _ in range(h+1)]
    for i in range(k+1):
        for j in range(k-i+1):
            l = k-i-j
            T[j+2*l].append((i,j,l,comb(k,i)*comb(k-i,j)))
    return T

@lru_cache(maxsize=200000)
def lift(a,b,c,h):
    if (a>0)+(b>0)+(c>0)<=1: return max(a,b,c)
    # Squared coefficients of (a+b*z+c*z**2)**(h/2).
    U = [sum(r*a**i*b**j*c**k for i,j,k,r in layer)
         for layer in multinomials(h)]
    return root(sum(u*u for u in U),h)

def nested(P,h):
    if not P: return 0
    for _ in range(len(next(iter(P)))):
        A = defaultdict(lambda:[0]*3)
        for key,w in P.items():
            A[key[:-1]][key[-1]+1] = w
        P = {k:lift(*v,h) for k,v in A.items()}
    return P[()]

@lru_cache(None)
def columns(a):
    return [(p,sum(map(abs,p))) for p in product((-1,0,1),repeat=a) if sum(p)==0]

def advance(state,c,left):
    """Apply column c. Return the canonical state, increase of cycle rank."""
    old = sum(state,())
    new = tuple(x+y for x,y in zip(old,c))
    if any(abs(x)>left for x in new): return None
    S = {i for i,t in enumerate(c) if t}
    if not S: return state,0
    j = 0
    hit, merged, groups = 0, [], []
    for part in state:
        ix = range(j,j+len(part))
        if any(i in S for i in ix):
            hit+=1
            merged.extend(new[i] for i in ix)
        else:
            groups.append(part)
        j+=len(part)
    groups.append(tuple(sorted(merged)))
    return tuple(sorted(groups)),len(S)-hit

def bound(a,b,Q,factor,h):
    gamma = F(Q-1,Q)
    @lru_cache(None)
    def calc(state,k):
        if k==0:
            assert all(t==0 for part in state for t in part)
            return D
        s = sum(state,())
        order = sorted(range(a),key=lambda i:-abs(s[i]))  # stable ties
        P={}
        for col,w in columns(a):
            ans = advance(state,col,k-1)
            if ans is None: continue
            data,gain = ans
            key = tuple(col[i] for i in order[:-1])
            assert key not in P
            P[key]=mul(up(-factor*w+gamma*gain/2),calc(data,k-1))
        return nested(P,h)
    u = calc(((0,),)*a,b)
    states = calc.cache_info().currsize
    calc.cache_clear()
    return u,states

def enumerator(a,b):
    @lru_cache(None)
    def calc(state,k):
        if k==0: return Counter({(0,0):1})
        R = Counter()
        for p,w in columns(a):
            ans = advance(state,p,k-1)
            if ans is None: continue
            state1,gain = ans
            for (t,d),freq in calc(state1,k-1).items():
                R[w+t,d+gain]+=freq
        return R
    return calc(((0,),)*a,b)

def cert():
    print('scale',D)
    for Q,factor,targets in [(11,F(1),(1006,1282)), (13,F(1),(1287,1569)),
                              (17,F(31,30),(1776,2053)), (19,F(23,22),(2021,2296))]:
        total=1
        for h,bits in zip((Q-1,Q+1),targets):
            u,states = bound(5,7,Q,factor,h)
            print('Q',Q,'factor',factor,'h',h,'states',states,'numerator',u,
                  'strict upper exponent',F(bits,10))
            assert u**(10*h)<(D**(10*h)<<bits)
            total*=u**h
        assert sum(targets)<240*(Q-1)
        assert total<(D**(2*Q)<< (24*(Q-1)))
        print('strict inequality at Q',Q,'PASS')
    for a,b,factor in [(5,1,F(25,14)),(5,7,F(60,49)),(5,11,F(15,11))]:
        if b==1:
            T=Counter((w,max(0,w-1)) for _,w in columns(a))
        else:
            T=enumerator(a,b)
        e=(a-1)*(b-1 if b>1 else 1)
        val=sum(n*up(-factor*w+F(h,2)) for (w,h),n in T.items())
        print('base',a,b,'patterns',sum(T.values()),'factor',factor,
              'upper numerator',val,'threshold',D<<(e//2))
        assert val < (D << (e//2))
    assert (D+up(F(3,2)-F(25,9)))**2<2*D*D
    print('one-coordinate base PASS')


def rank(A):
    """Independent rational rank by integer elimination."""
    pivots = {}
    for row in A:
        w=list(row)
        while any(w):
            j=next(i for i,x in enumerate(w) if x)
            if j not in pivots:
                pivots[j]=w
                break
            p=pivots[j]
            w=[x*p[j]-y*w[j] for x,y in zip(w,p)]
    return len(pivots)

def line_data(dims):
    points = list(product(*(range(d) for d in dims)))
    lines = {tuple(int(x[:j]+x[j+1:]==p[:j]+p[j+1:]) for x in points)
             for p in points for j in range(len(dims))}
    return sorted(lines)

def dspace(word,lines):
    S = [i for i,w in enumerate(word) if w]
    A = [[r[i] for i in S] for r in lines]
    assert all(sum(a*word[i] for i,a in zip(S,r))==0 for r in A)
    return len(S)-rank(A)

def direct_tests():
    # Exhaust all 3x3 ternary arrays, independently of the DP.
    L=line_data((3,3))
    T={}
    for w in product((-1,0,1),repeat=9):
        if all(sum(a*b for a,b in zip(w,r))==0 for r in L):
            T[w]=dspace(w,L)
    assert Counter((sum(map(abs,u)),d) for u,d in T.items())==enumerator(3,3)
    print('3 x 3 arrays',len(T))
    triples=0
    LL=line_data((3,3,3))
    Z=0
    for u in T:
        for v in T:
            w=tuple(-a-b for a,b in zip(u,v))
            if w not in T:continue
            rows=u+v+w
            dim=dspace(rows,LL)
            assert 3*dim<=2*(T[u]+T[v]+T[w])
            Z+=up(F(dim,2)-sum(map(abs,rows)))
            triples+=1
    U,W=[bound(3,3,3,F(1),h)[0] for h in (2,4)]
    assert Z**2*D**4<=U**2*W**4
    print('3 x 3 x 3 arrays',triples,'direct sum checked against nested bound')

    # Direct polynomial multiplication for the ternary-coordinate norms.
    for h in (2,4,10,12,14,16,18,20):
        for x in ((1,2,3),(0,4,4),(5,0,0),(9,8,7)):
            P=[1]
            for _ in range(h//2):
                A=[0]*(len(P)+2)
                for i,a in enumerate(P):
                    for j,b in enumerate(x):A[i+j]+=a*b
                P=A
            n=sum(a*a for a in P)
            r=lift(*x,h)
            assert (r-1)**h<n<=r**h
    print('univariate powers PASS')

    # Small composite cycle n=15. Check full and restricted row ranks.
    # Nonzero changes here have all the primitive characters active.
    n=15
    L=line_data((5,3))
    checked=0
    for rows in product([p for p,w in columns(3)], repeat=5):
        if any(sum(r[i] for r in rows) for i in range(3)): continue
        v=[rows[i%5][i%3] for i in range(n)]
        if not any(v): continue
        A=[[v[(j+h)%n]+v[(j-h)%n] for j in range(n)] for h in range(n)]
        r=rank(A)
        d=dspace(sum(rows,()),L)
        r0=rank([[y for j,y in enumerate(w) if v[j]==0] for w in A])
        assert r==4 and r0<=r and r-r0<=d
        checked+=1
    print('cycle 15, primitive changes',checked,'rank checks PASS')

if __name__=='__main__':
    cert()
    direct_tests()
    print('PASS')
