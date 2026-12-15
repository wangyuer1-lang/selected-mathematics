from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path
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


def canon(t):return tuple(sorted(t))
def join(a,b):return canon(a+b)
def chain(sites):
    t=sites[-1]
    for s in reversed(sites[:-1]):t=join(s,(t,))
    return t

@cache
def unmarked(t):return U(t)
def diff(a,b):
    p=Counter(a)
    p.subtract(b)
    return clean(p)

@cache
def zp(k,l):
    # z^k (1-z)^l
    return [(k+i,(-1)**i*comb(l,i)) for i in range(l+1)]

@cache
def rooted(t):
    # Rooted connected-set polynomial S_t of the paper from full forests.
    out=Counter()
    for (i,q),v in rootU(t).items():
        for h,m in zp(len(q),sum(q)-len(q)):
            out[i,h]+=v*m
    return clean(out)

@cache
def single(t):return marks(unmarked(t),1)

def deficit(T,T2,d):
    n=size(T)
    out=Counter()
    for (k,(i,j)),v in marks(diff(unmarked(T),unmarked(T2)),2).items():
        if n-i-j==d:
            # z times the ordered second derivative at the base point
            for r,a in zp(k-1,d-(k-2)):
                out[i,r]+=v*a;out[j,r]+=v*a
    return clean(out)

def layer(a,b):
    assert list(map(size,a))==list(map(size,b))
    p,q=size(a[0]),size(a[-1])
    assert p>q
    w=sum(map(size,a[1:-1]))
    assert single(a[-1])==single(b[-1])
    delta=[]
    for t,u in zip(a,b):
        delta.append({(size(t)-i,r):c for (i,r),c in
                      diff(rooted(t),rooted(u)).items()})
    d=min(k for elt in delta for k,r in elt)
    assert 1<=d<=q-2
    e=[{h:c for (k,h),c in row.items() if k==d} for row in delta]
    out=Counter();g=Counter();j=0
    for i,site in enumerate(a[:-1]):
        if i:j+=size(site)
        g.update(e[i])
        for h,c in g.items():
            out[p+j-d,h+1]+=c;out[p+j,h+1]-=c
            out[q+w-j,h+1]+=c;out[q+w-j-d,h+1]-=c
    for h,c in e[0].items():
        out[p+w,h+1]+=c;out[q-d,h+1]+=c
    assert clean(out)
    assert clean(out)==deficit(chain(a),chain(b),d),(a,b,d,out)
    return d,bool(e[0])

def test(a,b,c,f,middle,stats,allcuts=False):
    left=[join(a,c),*middle,join(b,f)]
    right=[join(b,c),*middle,join(a,f)]
    t,u=chain(left),chain(right)
    n=size(t)
    if allcuts:
        assert unroot(t)==unmarked(t) and unroot(u)==unmarked(u)
    delta=diff(unmarked(t),unmarked(u))
    assert delta
    one=marks(delta,1)
    two=marks(delta,2)
    h=max(j for _,(_,j) in two)
    full=max(k[-1] for k in delta)
    assert h>=max(i for _,(i,) in one)
    assert 3*h>=n+2 and h<=full
    stats['switches']+=1
    if not middle:stats['adjacent']+=1
    if 3*full==n+2:stats['sharp full']+=1
    if 3*h==n+2:stats['sharp marks']+=1
    if size(a)>size(b):
        seq=list(map(size,[c,*middle,f]))
        if seq!=seq[::-1]:
            assert 2*h>=n
            stats['nonpalindromic']+=1
            return
        right=right[::-1]
    elif size(c)==size(f):
        assert 2*h>=n
        stats['equal sizes']+=1
        return
    p,q=size(left[0]),size(left[-1])
    assert p>q and size(right[-1])==q
    if single(left[-1])!=single(right[-1]):
        assert h==n-q
        stats['large row']+=1
        return
    d,end=layer(left,right)
    stats['first loss']+=1
    if not end:stats['interior first']+=1
    if n<3*d+4:stats['short middle']+=1

def blocks(N):
    pool=[];out=[]
    for k in range(1,N+1):
        level=[canon(t) for t in bags(k-1,pool)]
        pool+=level
        out.append(level)
    return out

def switches(N):
    r=blocks(N-2)
    @cache
    def seq(w):
        if not w:return [()]
        return [(u,)+v for k in range(1,w+1) for u in r[k-1] for v in seq(w-k)]
    @cache
    def pairs(s):
        return [(a,b) for i in range((s+1)//2,s+1) for a in r[i] for b in r[s-i]
                if (i,a)>(s-i,b)]
    for n in range(4,N+1):
        row=Counter()
        for j in range(1,n-2):
            for k in range(1,n-1-j):
                for (a,b),(c,f),mid in product(pairs(j),pairs(k),seq(n-2-j-k)):
                    test(a,b,c,f,mid,row,n<=9)
        print(n,dict(row),flush=True)
    print('Direct subset checks for distinct rooted inputs:',cuts.cache_info().currsize)
    cuts.cache_clear();rootU.cache_clear();unmarked.cache_clear()
    single.cache_clear();rooted.cache_clear()

def examples():
    leaf=()
    stem=(leaf,)
    X,Y=(leaf,leaf),(stem,)
    row=Counter()
    for _ in range(2):
        n=size(X)
        for i in range(1,n-1):
            if (n-2)%i:continue
            for tree in blocks((n-2)//i)[-1]:
                mid=(tree,)*(i-1)
                test(X,Y,(tree,),(),mid,row)
                t=chain([join(X,(tree,)),*mid,Y])
                u=chain([join(Y,(tree,)),*mid,X])
                assert max(k[-1] for k in diff(U(t),U(u)))==n
        X,Y=join(X,(Y,)),join(Y,(X,))
    # A smaller first loss on a pair of unequal interior decorations.
    # At the ends use the two rootings on six vertices.
    test((leaf,),(),X,Y,((leaf,leaf),(stem,)),row)
    # A bare path through the unequal-order construction.
    test(X,Y,(leaf,),(),((),(),()),row)
    print('Additional examples',dict(row))


def rigid(N):
    pairs=0
    for n,ll in enumerate(blocks(N),1):
        found=set()
        key={}
        for t in ll:
            top=tuple(sorted((j,p,a) for (j,p),a in rootU(t).items() if j>2))
            k=(top,tuple(sorted(U(t).items())))
            if k in key:found.add(frozenset((t,key[k])))
            key[k]=t
        expected=set()
        a,b=((),()),(((),),)
        while size(a)<n:a,b=join(a,(b,)),join(b,(a,))
        if size(a)==n:expected.add(frozenset((a,b)))
        assert found==expected
        pairs+=len(found)
        if found:print('Linear rooted difference',n,len(ll),len(found))
    print('Rooted orders through',N,'total pairs',pairs)
    rootU.cache_clear()

@cache
def opened(t):
    # Marked root block, other blocks specialized to the base point.
    out=Counter()
    for (i,p),v in rootU(t).items():
        for h,q in zp(len(p),sum(p)-len(p)):
            out[i-1,h]+=v*q
    return clean(out)

def hosts(N):
    r=blocks(N)
    @cache
    def seq(w):
        if not w:return [()]
        return [(u,)+v for k in range(1,w+1) for u in r[k-1] for v in seq(w-k)]
    def raw(c,mid):
        # Partition by the first and last path cuts.
        m=len(mid)
        out=Counter()
        for i in range(m+1):
            start=opened(chain((c,)+mid[:i]))
            for j in range(i,m+1):
                stop=opened(chain(((),)+mid[j:][::-1]))
                for (a,s),f in start.items():
                    if not a:continue
                    for (b,t),g in stop.items():
                        if b:out[a,b,s+t+int(j>i)]+=f*g
        return clean(out)
    for n in range(4,N+1):
        checked=ok=0
        for b in range(1,n-2):
            for c,mid in product(r[b],seq(n-b-2)):
                a=raw(c,mid)
                sym=all(a.get((j,i,h),0)==v for (i,j,h),v in a.items())
                assert sym==(len(c)==1 and all(v==c[0] for v in mid))
                checked+=1
                ok+=int(sym)
        print('Nonadjacent hosts',n,'checked',checked,'symmetric',ok,flush=True)
    opened.cache_clear();rootU.cache_clear()

def larger():
    a,b=((),()),(((),),)
    while size(a)<12:a,b=join(a,(b,)),join(b,(a,))
    n=12
    cases=0
    for i in (2,5,10):
        for j in blocks((n-2)//i)[-1]:
            mid=(j,)*(i-1)
            t=chain([join(a,(j,)),*mid,b])
            u=chain([join(b,(j,)),*mid,a])
            delta=diff(U(t),U(u))
            assert max(k[-1] for k in delta)==12
            cases+=1
    print(34,'vertices, largest differing part 12, cases',cases)

if __name__=='__main__':
    switches(11)
    examples()

    rigid(12)
    hosts(11)
    larger()
