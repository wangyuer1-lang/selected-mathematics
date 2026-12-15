"""Independent finite checks of ACR-S00D (standard Python 3.10+)."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb

@cache
def size(t):
    return 1+sum(map(size,t))

def bags(n,pool,start=0):
    if n==0:
        yield ()
        return
    for i in range(start,len(pool)):
        a=pool[i]
        if size(a)>n:break
        for rest in bags(n-size(a),pool,i):
            yield (a,)+rest

def edges(t):
    out=[]
    def visit(v,i):
        for w in v:
            j=len(out)+1
            out.append((i,j))
            visit(w,j)
    visit(t,0)
    return out

@cache
def cuts(t):
    """Direct kept-edge subsets, root component and other components."""
    E=edges(t)
    n=size(t)
    out=Counter()
    for mask in range(1<<(n-1)):
        group=list(range(n))
        for k,(i,j) in enumerate(E):
            if (mask>>k)&1:group[j]=group[i]
        count=Counter(group)
        a=count.pop(0)
        out[a-1,tuple(sorted(count.values()))]+=1
    return out

def unroot(t):
    out=Counter()
    for (i,p),v in cuts(t).items():
        out[tuple(sorted(p+(i+1,)))]+=v
    return out
def rooted(n):
    pool=[]
    by=[[]]
    for m in range(1,n+1):
        block=list(bags(m-1,pool))
        by.append(block)
        pool.extend(block)
    return by

def unary(a,k):
    for _ in range(k):a=(a,)
    return a
def I(r):return unary((),r-1)

def witnesses(h):
    Y=((),())
    return (((),(),unary(Y,h-1)),((),I(h+1)),((),unary(Y,h)),((),(),I(h+1)))

def join(a,b,k):
    return a+(unary(b,k),)

def order_pair(a,b):
    return size(a)-1,size(b)-1

def ordered(n,L,X):
    # Cores fit in the two halves. This is a bijection because two
    # possible cuts of a single odd tree give the same stripped cores.
    for l in range(min(L,n//2-1)+1):
        if not X[l]: continue
        for ia,a in enumerate(X[L]):
            for ib in range(len(X[l]) if l!=L else ia+1):
                yield a,X[l][ib],n-L-l-2

def packed(t):
    """Every coefficient of C is < 2**(n+1), z-degree < n+1."""
    n=size(t)
    z=1<<(n+1)
    y=1<<((n+1)**2)
    def rec(v):
        p=y
        w=0
        for u in v:
            f,g=rec(u)
            p*=z+f
            w+=f+g
        return p,w
    p,w=rec(t)
    return p+z*w

def count_three(t,h):
    # Root anywhere. List the descendant sets cut off by deleting one edge.
    sets=[]
    def descend(r,start):
        a=start+1
        for child in r:
            b=descend(child,a)
            sets.append(((1<<(b-a))-1)<<a)
            a=b
        return a
    n=descend(t,0)
    ans=0
    for i,j in combinations(sets,2):
        a,b=sorted([i.bit_count(),j.bit_count()])
        if i&j:
            orders=[a,b-a,n-b]
        else:
            orders=[a,b,n-a-b]
        ans+=sorted(orders)==[1,h+2,2*h+5]
    return ans

def witnesses_check():
    for h in range(1,33):
        a,b,c,d=witnesses(h)
        assert order_pair(a,b)==(h+4,h+2) and order_pair(c,d)==(h+4,h+3)
        t=join(a,b,h)
        u=join(c,d,h-1)
        assert size(t)==size(u)==3*h+8
        assert packed(t)==packed(u)
        assert (count_three(t,h),count_three(u,h))==(6,7)
        if h<=2:
            m,n=unroot(t),unroot(u)
            def marks(r,q):
                out=Counter()
                for part,f in r.items():
                    for sub in combinations(part,q):out[len(part),sub]+=f
                return out
            assert marks(m,1)==marks(n,1)
            assert marks(m,2)!=marks(n,2)
    print('Switching family, 1 through 32: complete connected-set polynomials agree.')
    print('The (1,h+2,2h+5) partitions occur 6 vs 7 times in all 32 pairs.')
    print('Direct edge masks for h=1,2: one-mark counts agree, two-mark counts differ.')

def single_checks(Ts,z,y):
    """Two ways to calculate the gradients, plus a Hessian entry per unique maximum."""
    s=1-z
    @cache
    def p(r):
        v=1
        for a in r:v*=z+y*p(a)
        return v
    @cache
    def inv(r):
        a,b=divmod((y-1)*p(r)+z,y-s)
        assert not b
        return a
    @cache
    def tot(r):
        return inv(r)+sum(map(tot,r))
    def e(r):
        a,b=divmod((y-1)*(tot(r)-inv(r))-inv(r)+1,y-s)
        assert not b
        return a
    def coeff(r,j):
        # F=(1-t)/(1-st) t^(r-1) p(1/t) through r-1.
        @cache
        def f(v):
            ans=[1]
            for u in v:
                a=f(u)+[z]
                nxt=[0]*(len(a)+len(ans)-1)
                for i,b in enumerate(ans):
                    for k,c in enumerate(a):nxt[i+k]+=b*c
                ans=nxt
            return ans
        a=f(r)
        assert len(a)==size(r)
        if j>=len(a):return 0
        return a[j]-z*sum(s**(j-1-i)*a[i] for i in range(j))
    @cache
    def x(i):return z*s**(i-1)
    @cache
    def jac(d,k):
        # dX/dY=(1-X)^2, d^2 X/dY^2=-2(1-X)^3.
        if d<0:return 0
        return sum(comb(k,i)*(-z)**i*comb(d-1,i-1)*s**(d-i)
                   for i in range(1,min(k,d)+1)) if d else 1
    @cache
    def dy(i):return sum(y**(q-1)*jac(i-q,2) for q in range(1,i+1))
    @cache
    def jet(part,L):
        v,grad,hess,one=1,0,0,0
        for i in part:
            u=jac(i-L,2) if L else 0
            hess=hess*x(i)+2*one*u-2*v*jac(i-2*L,3)
            one=one*x(i)+v*u
            grad=grad*x(i)+v*dy(i)
            v=v*x(i)
        return v,grad,hess
    ncase=unique=0
    for a,b,k in Ts:
        t=join(a,b,k)
        N=size(t)
        L,l=order_pair(a,b)
        r=unroot(t)
        val=grad=hess=0
        for q,m in r.items():
            f,g,d=jet(q,L)
            val+=m*f
            grad+=m*g
            hess+=m*d
        assert val==z
        assert grad==y**(k+1)*inv(a)*inv(b)+z*(e(a)+e(b))
        if L>l:
            assert hess==-2*coeff(b,N-2*L)
            unique+=1
        ncase+=1
    print(f'Direct derivatives at z={z}, y={y}: {ncase} gradients, {unique} diagonal Hessian entries.')

P=(1<<127)-1
x=27593276989716471639
z=5846482118795715279
@cache
def key(t):
    e=x
    w=0
    for a in t:
        f,g=key(a)
        e=e*(z+f)%P
        w+=f+g
    return e,w%P
@cache
def sub(k):
    y=pow(x,k,P)
    h=(x*y-1)*pow(x-1,-1,P)%P
    d=sum((k+1-i)*pow(x,i,P)for i in range(1,k+1))
    return (y,z*h%P,(z*z*d)%P)
def fingerprint(a,b,k):
    f,g=key(a)
    u,v=key(b)
    c,h,d=sub(k)
    return (c*f*u+h*(f+u)+z*(g+v)+d)%P

@cache
def rootU(t):
    w={(1,()):1}
    for c in t:
        q=Counter()
        for (i,p),a in w.items():
            for (j,u),b in rootU(c).items():
                joint=tuple(sorted(p+u))
                q[i+j,joint]+=a*b
                q[i,tuple(sorted(joint+(j,)))]+=a*b
        w=q
    return w
def U(t):
    g=Counter()
    for (i,p),a in rootU(t).items():
        g[tuple(sorted(p+(i,)))]+=a
    return g


def clean(p):
    return {a:b for a,b in p.items() if b}

def marks(p,q):
    # Unordered choices give the same equality test.
    out=Counter()
    for part,v in p.items():
        for subset in combinations(part,q):
            out[len(part),subset]+=v
    return clean(out)


def recover(n,L,X,j):
    for l in range(min(L,n//2-1)+1):
        block=len(X[l])
        if not block:continue
        count=len(X[L])*block if l<L else block*(block+1)//2
        if j>=count:
            j-=count
            continue
        if l<L:
            ia,ib=divmod(j,block)
        else:
            ia=0
            while j>ia:
                j-=ia+1
                ia+=1
            ib=j
        return join(X[L][ia],X[l][ib],n-L-l-2)
    raise AssertionError('index')

def scan(X,n):
    total=safe=multi=extreme=0
    for L in range((n-1)//2+1):
        if not X[L]:continue
        h=n-2*L
        seen={}
        matches={}
        for j,(a,b,k) in enumerate(ordered(n,L,X)):
            l=size(b)-1
            test=(n>=3*L-3 or l<=h+1)
            total+=1
            safe+=test
            keycode=fingerprint(a,b,k)
            if keycode in seen:
                # The earlier l is no larger than this l.
                assert seen[keycode]>=0 and not test
                t=join(a,b,k)
                other=recover(n,L,X,seen[keycode])
                assert packed(t)==packed(other)
                m,u=U(t),U(other)
                assert marks(m,1)==marks(u,1)
                assert marks(m,2)!=marks(u,2)
                if keycode not in matches:
                    matches[keycode]=[marks(u,2)]
                second=marks(m,2)
                assert second not in matches[keycode]
                matches[keycode].append(second)
                multi+=1
                extreme+=(n==3*L-4)
            else:
                seen[keycode]=(-1 if test else j)
    print(f'{n:2} {total:10} {safe:10} {multi:10} {extreme:10}')
    return total,safe,multi,extreme

if __name__=='__main__':
    X=[[t for t in g if len(t)!=1] for g in rooted(11)[1:]]
    witnesses_check()
    Ts=[pair for n in range(2,13) for L in range((n-1)//2+1) for pair in ordered(n,L,X)]
    for z0,y0 in [(3,7),(-2,-4)]:single_checks(Ts,z0,y0)
    print('n  balanced    guaranteed    repeats  at_3L-4')
    cols=[scan(X,n) for n in range(2,23)]
    print('sums:',*(sum(c) for c in zip(*cols)))
    print('Every repeat after a first representative agrees in full one-mark counts and differs from every earlier member with two marks.')
    print('PASS')
