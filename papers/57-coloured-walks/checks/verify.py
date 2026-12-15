"""Exact walk reconstruction from principal submatrices; Python 3.10+."""
from itertools import combinations, product
from collections import Counter


def mv(a, b):
    return tuple(sum(x*y for x,y in zip(row,b)) for row in a)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def drop(a,i):
    return a[:i]+a[i+1:]


def coeff(a):
    """Descending coefficients of det(xI-A), by Newton identities."""
    n = len(a)
    u = a
    traces, d = [], [1]
    for k in range(1,n+1):
        traces.append(sum(row[i] for i,row in enumerate(u)))
        s = -dot(d,reversed(traces))
        assert s % k == 0
        d.append(s//k)
        if k<n:
            u = tuple(mv(a,col) for col in u)
    return tuple(d)


def adj(a,d,b):
    u = [b]
    for c in d[1:-1]:
        u.append(tuple(x+c*y for x,y in zip(mv(a,u[-1]),b)))
    return list(zip(*u))


def record(a,d,b):
    return tuple(dot(b,row) for row in zip(*adj(a,d,b)))


def mul(f,g):
    h = [0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            h[i+j]+=x*y
    return h


def sub(f,g):
    assert len(f)==len(g)
    return tuple(x-y for x,y in zip(f,g))


def recover(cards,b):
    n = len(b)
    d_i = [d for a,d in cards]
    f_i = [record(a,d,drop(b,i)) for i,(a,d) in enumerate(cards)]
    def primitive(cols):
        t = tuple(map(sum,zip(*cols)))
        q = tuple(range(len(t),0,-1))
        assert all(x%y==0 for x,y in zip(t,q))
        return [x//y for x,y in zip(t,q)]+[0]
    d, f = primitive(d_i), primitive(f_i)
    h = []
    for i in range(n):
        # Ignore only coefficients below x^(n-1). Use twice b_i times
        # the missing root constant to avoid any floating point step.
        p = sub(mul(f,d_i[i]),mul(d,f_i[i]))
        t = [b[i]]
        assert p[0]==b[i]**2
        for j in range(1,n):
            x = p[j]-sum(t[k]*t[j-k] for k in range(1,j))
            if j==n-1:
                t.append(x)
            else:
                assert x%(2*b[i])==0
                t.append(x//(2*b[i]))
        h.append(t)
    c = sum(t[-1] for t in h)
    assert c%(2-n)==0
    f[-1] = c//(2-n)
    for i,t in enumerate(h):
        v = t[-1]+f[-1]
        assert v%(2*b[i])==0
        t[-1] = v//(2*b[i])
    z = sub(sub(mul(f,d_i[0]),mul(d,f_i[0])),mul(h[0],h[0]))[n]
    assert z%f_i[0][0]==0
    d[-1] = z//f_i[0][0]
    for i,t in enumerate(h):
        assert sub(mul(f,d_i[i]),mul(d,f_i[i]))==tuple(mul(t,t))
    return tuple(d),tuple(f),list(map(tuple,h))


def parts(n):
    for v in product(range(3),repeat=n-1):
        a=(0,)+v
        if max(a)>0 and all(x<=max(a[:i])+1 for i,x in enumerate(a) if i):
            yield a


def system(a):
    n = len(a)
    d = coeff(a)
    cards = []
    for v in range(n):
        c = tuple(drop(row,v) for row in drop(a,v))
        cards.append((c,coeff(c)))
    def solve(b):
        dd,f,h = recover(cards,b)
        assert dd==d and h==adj(a,d,b) and f==record(a,d,b)
        return h
    return d, cards, solve


def orient(q):
    """Number of directions, for two colours."""
    reps = []
    for a,b in q:
        if not any(mul(a,d)==mul(b,c) for c,d in reps):
            reps.append((a,b))
    return len(reps)


def passes(q):
    n=len(q)
    def parallel(u,v):
        return mul(u[0],v[1])==mul(u[1],v[0])
    dirs=[]
    for t in q:
        targets=[(sub(t[0],u[0]),sub(t[1],u[1]))
                 for u in q if u!=t and t[0][0]==u[0][0]]
        dirs.append({i for i,w in enumerate(q) if any(parallel(w,z) for z in targets)})
    edges={(i,j) for i,j in combinations(range(n),2)
           if not parallel(q[i],q[j]) and i in dirs[j] and j in dirs[i]
           and len(dirs[i]|dirs[j])==n}
    while edges:
        reduced={v for v in range(n) if sum(v in e for e in edges)<3}
        keep={e for e in edges if not reduced.intersection(e)}
        if keep==edges:
            return False
        edges=keep
    return True


def check(a, count):
    n = len(a)
    d, cards, solve = system(a)
    ones = solve((1,)*n)
    data = {}
    for v in parts(n):
        cols = []
        for c in range(max(v)+1):
            index = tuple(int(x==c) for x in v)
            if index not in data:
                h = solve(tuple(1+x for x in index))
                data[index] = tuple(sub(t,y) for t,y in zip(h,ones))
                assert list(data[index])==adj(a,d,index)
            cols.append(data[index])
        q = list(zip(*cols))
        # Test the one-card rule on coordinate hyperplanes.
        for c,col in enumerate(cols):
            # A zero c-coordinate makes the missing-coordinate factor
            # vanish. In the general proof an arbitrary annihilator is used.
            order = lambda h: next((i for i,x in enumerate(h) if x),n+1)
            candidates = [i for i,h in enumerate(col) if any(h)]
            v0 = max(candidates,key=lambda i:order(col[i]))
            t = order(col[v0])
            mat,di = cards[v0]
            short = adj(mat,di,drop(tuple(int(x==c) for x in v),v0))
            assert [not any(z) for z in drop(col,v0)]==[order(z)>t for z in short]
        count['tests']+=1
        if len(set(q))==n:
            if len(cols)>=3:
                count['three colours, distinct']+=1
            else:
                k=orient(q)
                count['two colours, distinct']+=1
                count['two colours, at least n-1 directions']+=k>=n-1
                if k<n-1:count['extra recognitions by support']+=passes(q)


if __name__=="__main__":
    count=Counter()
    for n in range(3,6):
        edges=list(combinations(range(n),2))
        for bits in range(1<<len(edges)):
            a=[[0]*n for _ in range(n)]
            for t,(i,j) in enumerate(edges):
                a[i][j]=a[j][i]=(bits>>t)&1
            check(tuple(map(tuple,a)),count)
        print("through order",n,sorted(count.items()),flush=True)
    for n in range(3,8):
        a=tuple(tuple((i+j+i*j)%7-3 for i in range(n)) for j in range(n))
        check(a,Counter())
        _,_,solve=system(a)
        solve(tuple((-1)**i*(i+1) for i in range(n)))
    print("signed matrices and nonzero probes passed")
    q=[]
    for n in range(2,22,2):
        a=tuple(tuple(int(abs(i-j)==1) for i in range(n)) for j in range(n))
        d=coeff(a)
        q.extend(zip(*(adj(a,d,tuple(int(i%2==j)for i in range(n))) for j in (0,1))))
    assert orient(q)==len(q)
    print("all",len(q),"directions distinct for the even paths from order 2 to 20")
