"""Recompute the small certificates for ACR-S00E. Standard Python 3.10+."""
from collections import Counter, defaultdict
from functools import cache
from math import comb
from itertools import combinations_with_replacement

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




def branch(t):
    g=Counter()
    for (a,b),z in rootU(t).items():
        g[b]+=z
        g[tuple(sorted(b+(a,)))]+=z
    return g

@cache
def vertices(t):
    return (t,)+sum((vertices(a) for a in t),())

@cache
def counts(t):
    return Counter(map(size,vertices(t)))

def coeff(g,*index):
    return g[tuple(sorted(index))]

def direct(g,p,j):
    # x^2 h_j in log Q. All other variables are zero.
    return (coeff(g,p,p,j)-coeff(g,p)*coeff(g,p,j)
            +coeff(g,j)*(coeff(g,p)**2-coeff(g,p,p)))

def expansion(t,p,j):
    total=0
    for v in vertices(t):
        a=size(v)
        if a<=p:continue
        T=counts(v)[p]
        c=counts(v)[j]-(a==j)
        sigma=sum(counts(u)[p] for u in vertices(v) if size(u)==2*p)
        if a==j:
            total+=(T*T+T)//2-sigma
        if a==j+p:
            total-=T*(T+c)
        if a==j+2*p:
            total+=comb(T,2)+sigma+T*c
            total-=sum(counts(u)[p] for u in vertices(v) if size(u)==j)
            total+=sum(counts(u)[p]+counts(u)[j] for u in vertices(v) if size(u)==p+j)
        if a==2*p:
            total-=T*c
    return total

def exact_formula(X):
    terms=offtop=masks=0
    for n in range(2,12):
        for t in X[n]:
            q=branch(t)
            if n<=9:
                z=Counter()
                for (i,r),m in cuts(t).items():
                    z[r]+=m
                    z[tuple(sorted(r+(i+1,)))]+=m
                assert q==z
                masks+=1
            for p in range(2,n):
                for j in range(p+1,n+1):
                    directval=direct(q,p,j)
                    assert directval==expansion(t,p,j),(t,p,j,directval,expansion(t,p,j))
                    terms+=1
                    offtop+=(j+2*p>n)
    print('Quadratic coefficient identities:',terms,'above the tree order:',offtop)
    print('Direct edge-subset comparisons:',masks)

@cache
def old(t,p):
    """Keep vertices of subtree order >p, with residual vertex weights."""
    return (size(t)-sum(size(c) for c in t if size(c)>p),
            tuple(sorted(old(c,p) for c in t if size(c)>p)))

def testlayer(t,p):
    # A vertex orbit is specified by the sequence of weighted
    # descendant trees down the root-to-vertex path.
    totals=defaultdict(set)
    direct=defaultdict(set)
    orbitkids=defaultdict(set)
    def visit(a,key):
        totals[key].add(counts(a)[p])
        direct[key].add(sum(size(c)==p for c in a))
        for c in a:
            if size(c)>p:
                dest=key+(old(c,p),)
                orbitkids[key].add(dest)
                visit(c,dest)
    visit(t,(old(t,p),))
    if any(max(row)-min(row)>1 for row in totals.values()):return False
    for key,kids in orbitkids.items():
        v=sum(len(totals[c])>1 for c in kids)
        cap=(key[-1][0]-1)//p
        if len(key)==1:continue
        if v>1 or (v==1 and direct[key] not in ({0},{cap})):return False
    return True

@cache
def local(t):
    return all(testlayer(t,p) for p in range(2,size(t)) if counts(t)[p])

@cache
def same(t):
    return (len(set(t))==len(set(map(size,t))) and all(map(same,t)))

def classify(X):
    print('order      all    sibling condition    local condition')
    first=None
    for n,g in enumerate(X):
        if n==0:continue
        simple=small=0
        for t in g:
            ok=local(t)
            simple+=same(t)
            small+=ok
            assert not same(t) or ok
            if first is None and not ok:first=(n,t)
        print(f'{n:3} {len(g):10} {simple:20} {small:18}')
    print('first outside the local condition:',first)
    for p in range(2,15):
        for a in range(1,6):
            for b in range(1,6):
                st=((),)*p
                un=(((),)*(p-1),)
                t=(st,)*a+(un,)*b
                assert local(t) and not same(t)
    print('Mixed star and stem examples:',13*5*5)

def terminal(X):
    cases=0
    for p in range(2,6):
        for j in range(1,p+1):
            n=2*p+j
            if n>12:continue
            for t in X[n]:
                if max(map(size,t),default=0)>=p+j:continue
                cases+=1
                c=counts(t)[p]
                g=branch(t)
                if p==j:
                    assert coeff(g,p,p,p)==comb(c,2)
                else:
                    r=sum(counts(v)[j] for v in vertices(t) if size(v)==p)
                    assert coeff(g,p,p,j)==comb(c,2)+c*counts(t)[j]-r
                    # Here [x h_j] log Q = -r.
                    assert coeff(g,p,j)-c*counts(t)[j]==-r
    print('Terminal low-variable identities:',cases)

def one_color(t,weights):
    # Evaluate all but the weight grading at fixed integers modulo P.
    pows=[1]
    for c in t:
        h=one_color(c,weights)
        pows=times(pows,h,len(pows)+len(h))
    n=size(t)
    pows.append(sum(v*weights[n-i] for i,v in enumerate(pows))%P)
    return tuple(pows)

P=(1<<61)-1
def times(a,b,m):
    e=[0]*min(m+1,len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b[:len(e)-i]):
            e[i+j]=(e[i+j]+x*y)%P
    return e


def moment_id(t,p):
    # Labelled by old weighted descendant-tree sequence. Canonical
    # automorphism-orbit names are independent of the p refinements.
    by=Counter(); squares=Counter()
    def visit(a,key):
        s=size(a)
        total=counts(a)[p]
        by[key]+=total
        squares[s]+=total**2
        for c in a:
            if size(c)>p:
                visit(c,key+(old(c,p),))
    visit(t,())
    return tuple(by[k] for k in sorted(by))+tuple(squares[s] for s in sorted(squares))


def first_difference(w,t,u,p):
    """Compare refined subtree multisets at each old vertex orbit."""
    groups=defaultdict(Counter)
    def visit(q,key,scale):
        groups[(size(q),key)][old(q,p-1)]+=scale
        for c in q:
            if size(c)>p:
                visit(c,key+(old(c,p),),scale)
    for q,scale in [(w,-2),(t,1),(u,1)]:
        visit(q,(),scale)
    s=min(n for (n,k),counts_ in groups.items() if any(counts_.values()))
    exceptional=[k for (n,k),row in groups.items() if s==n and any(row.values())]
    if len(exceptional)!=1:return False
    def descend(q,path):
        if not path:return [q]
        return [child for c in q if size(c)>p and old(c,p)==path[0]
                for child in descend(c,path[1:])]
    key=exceptional[0]
    if len(descend(w,key))!=1:return False
    if p==2:return True
    x,=descend(t,key)
    y,=descend(u,key)
    return bool(set(old(x,p-1)[1])&set(old(y,p-1)[1]))

def testgroups(X):
    for n in range(2,len(X)):
        bad=set();probes=0;survivors=0;example=None;removed=0
        for p in range(2,n):
            groups=defaultdict(dict)
            for t in X[n]:
                groups[old(t,p)][old(t,p-1)]=t
            for key,reps in groups.items():
                if len(reps)<2:continue
                idx=defaultdict(list)
                data=[]
                for v,t in reps.items():
                    a=moment_id(t,p)
                    rec=(a,Counter(v[1]),t)
                    data.append(rec)
                    idx[tuple(2*f for f in a)].append(rec)
                for (a,f,t),(b,g,u) in combinations_with_replacement(data,2):
                    probes+=1
                    for m,q,w in idx.get(tuple(r+s for r,s in zip(a,b)),()):
                        survivors+=1
                        if f+g!=q+q:
                            bad.add((p,old(w,p-1)))
                            assert p==2 and first_difference(w,t,u,p)
                            removed+=1
                            if not example: example=(p,w,t,u)
        ok=[t for t in X[n] if all((p,old(t,p-1)) not in bad for p in range(2,n))]
        setok=set(ok)
        assert all(not local(t) or t in setok for t in X[n])
        print('assignments',n,probes,survivors,len(ok),len(X[n])-len(ok),'exceptional pairs removed',removed,flush=True)
        if example and n<=14:print('first obstruction to this test:',example,flush=True)

def finite(X):
    from random import Random
    rng=Random(784351)
    w=tuple(rng.randrange(1,P) for _ in range(30))
    q={t:one_color(t,w) for g in X[:11] for t in g}
    count=target=0
    for d in range(2,11):
        pool=sum(X[1:d],[])
        for m in range(min(21-2*d,d+1)+1):
            cut=d+m
            fs=[]
            for forest in bags(m,pool):
                x=[1]
                for t in forest:x=times(x,q[t],m)
                fs.append(x)
            keys=set()
            for t in X[d]:
                if not local(t):continue
                h=times(q[t],q[t],cut)
                for f in fs:
                    keys.add(tuple(times(h,f,cut)))
            target+=len(keys)
            assert len(keys)==len(fs)*sum(local(t)for t in X[d])
            for b,c in combinations_with_replacement(X[d],2):
                if b==c and local(b):
                    count+=len(fs)
                    continue
                h=times(q[b],q[c],cut)
                for f in fs:
                    assert tuple(times(h,f,cut)) not in keys
                    count+=1
    print('Complete parameter scan up to order 22, d=2..10 and 0<=m<=d+1')
    print('Eligible targets:',target,'all competitors including targets:',count)
if __name__=='__main__':
    o=()
    u=(o,)
    v=(o,o)
    w=(u,)
    rows=[(o,o,u,v,w),(o,o,o,o,w,w),(u,u,v,v)]
    vals=[unroot(t)[1,1,3,3,3] for t in rows]
    assert vals==[4,6,3]
    print("First obstruction by direct cuts of the order-eleven subtrees:",vals)
    X=rooted(14)
    exact_formula(X)
    terminal(X)
    classify(X)
    testgroups(X)
    finite(X)
    print('PASS')
