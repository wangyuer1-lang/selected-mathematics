"""Exact finite checks of ACR-J05D, using Python and SymPy."""
from itertools import combinations, product
from collections import defaultdict
from math import factorial, gcd
from sympy import Matrix, zeros, eye, ones, ZZ, diag
from sympy.matrices.normalforms import smith_normal_form


def smith(M):
    s = [int(abs(x)) for x in smith_normal_form(M, domain=ZZ).diagonal() if x]
    return len(s), [a for a in s if a > 1]


def bits(z,n):
    return [(z >> j) & 1 for j in range(n)]


def check_examples():
    A = [3 ^ a for a in (0,1,2,4,8,15)]
    masks = [sum(1 << x for x in range(16) if not (r & x).bit_count() % 2)
             for r in range(1,16) if r not in A]
    ok = [p for p in range(1 << 16) if p.bit_count() == 8 and
          all((p&m).bit_count() == 4 for m in masks)]
    assert len(ok) == 12 and len(masks) == 9
    base = Matrix(bits(ok[0],16))
    diff = Matrix.hstack(*(Matrix(bits(z,16))-base for z in ok))
    assert smith(diff) == (6,[2])
    assert Matrix([bits(m,16) for m in masks]+[[1]*16]).rank() == 10
    print('16 rows, 9 queries:',len(ok),'patterns,',12*factorial(8)**2,
          'permutations, projected Smith',smith(diff))
    w = [15,-23,-4,-2,32,-46,-30,36,18,-7,-20,31]
    assert sum(w) == 0 and gcd(*w) == 1
    ok = [z for z in range(4096) if not sum(w[j] for j in range(12)
                                           if (z >> j) & 1)]
    L = [int(a,16) for a in
         '000 058 0CC 134 1A3 1FB 21A 28E 2F1 417 4B8 550 5C4 70D 712 786 7DE'.split()]
    assert ok == L + [4095 ^ a for a in reversed(L)]
    assert all(any((z >> i)&1 for z in L) for i in range(11))
    assert all(not (z & 1263).bit_count() % 2 for z in ok)
    assert w[2]-2*w[3] == 0 and (1263 >> 2) & 1
    gen = [88,204,308,419,538,753,1047,1208,1360,1805,2081]
    assert set(gen) <= set(ok)
    B = Matrix([bits(z,12) for z in gen])
    minor = [abs(B[:,[j for j in range(12) if j!=i]].det()) for i in range(12)]
    assert minor == [2*abs(a) for a in w]
    full = Matrix([bits(z,12) for z in ok])
    assert smith(B) == smith(full) == (11,[2])
    N = sum(map(abs,w))+2*len(w)
    assert N == 288
    print('12 weights:',len(ok),'zero sums, Smith',smith(full),'minors',minor)
    print('  star construction:',N,'rows,',N-len(w),'pair queries')


def binary_graph():
    # Fifteen even, nonempty subsets of five labels. Coordinates are sums
    # of real parameters on the corresponding subsets. Their binary span
    # has index two. Use five independent edges of determinant two.
    first = [3,6,5,9,17]
    other = [z for z in range(1,32) if z.bit_count()%2 == 0 and z not in first]
    M = Matrix([bits(z,5) for z in other+first])
    F = M[:10,:]*M[10:,:].inv()
    assert all(a.is_Integer for a in F)
    P = eye(10).row_join(-F)
    B = []
    for v in product([0,1],repeat=5):
        x = F*Matrix(v)
        if set(x) <= {0,1}:
            B.append([int(i) for i in x]+list(v))
    assert len(B) == 6 and smith(Matrix(B)) == (5,[2])
    return P,B


def bezout(a,b):
    if b == 0:
        assert abs(a) == 1
        return a,0
    s,t = bezout(b,a%b)
    return t,s-t*(a//b)


def intact(P):
    t,s = P.shape
    assert P[:,:t-1] == eye(t)[:,:t-1]
    for j in range(s):
        supp = [i for i in range(t) if P[i,j]]
        if not supp or (len(supp) == 1 and supp[0]<t-1 and j != supp[0]):
            return False
    return True


def lower_one(P,B):
    # Chamber signs by lexicographic perturbation of the last coordinate.
    t,s = P.shape
    assert intact(P)
    e = eye(t)[:,t-2]
    def positive(p,side):
        for x in [p[-1],*p[:t-2],side*p[-2]]:
            if x:return 1 if x > 0 else 0
        raise AssertionError('zero column')
    u = [positive(P[:,j],-1) for j in range(s)]
    v = [positive(P[:,j],1) for j in range(s)]
    U,W = P*Matrix(u),-P*Matrix([1-x for x in u])
    assert P*Matrix(v) == U+e and min(U[-1],W[-1]) > 0
    for k in range(1000):
        for c in range(k+1):
            d = (k+1)*U+W+c*e
            a,b = map(int,d[-2:])
            if gcd(a,b)!=1:continue
            f,g = bezout(a,b)
            assert f*a+g*b == 1
            Q = eye(t-1)[:,:t-2].row_join(
                (-d[:t-2,:]*Matrix([[f,g]])).col_join(Matrix([[b,-a]])))
            assert Q*d == zeros(t-1,1)
            aug = Matrix.hstack(P,*([-U]*(k-c)+[-U-e]*c+[-U]))
            PP = Q*aug
            if not intact(PP):continue
            new = [x+[0]*(k+1) for x in B]
            for i in range(k):
                new.append((u if i<k-c else v) + bits(1<<i,k+1))
            new.extend([u+[0]*k+[1],[1-x for x in u]+[1]*(k+1)])
            assert not any(PP*Matrix(new).T)
            assert smith(Matrix(new)) == (PP.cols-PP.rows,[2])
            assert all(any(i) for i in zip(*new))
            print('  rank',t,'to',t-1,'(k,c)',(k,c),
                  'columns',PP.cols,'binary solutions',len(new))
            return PP,new
    raise AssertionError('finite test search exhausted')


def subset_sums(w):
    vals = [0]
    for x in w:
        vals += [v+x for v in vals]
    return vals


def compress():
    P,B = binary_graph()
    print('Codimension reduction from 15 coordinates, 10 equations, Smith',smith(Matrix(B)))
    while P.rows>1:
        P,B = lower_one(P,B)
    w = [int(x) for x in P]
    assert gcd(*w) == 1
    assert len(w) <= 40
    k = len(w)//2
    inverse = defaultdict(list)
    for x,v in enumerate(subset_sums(w[:k])):
        inverse[v].append(x)
    sol = [bits(x+(y<<k),len(w)) for y,v in enumerate(subset_sums(w[k:]))
           for x in inverse.get(-v,())]
    assert sorted(B) == sorted(sol)
    print('  final list checked independently by meet in the middle')
    print('  w =',w)
    print('  Smith',smith(Matrix(sol)), 'solutions',len(sol))
    w.append(-sum(w))
    lifted = [v+[0] for v in sol]+[[1-i for i in v]+[1] for v in sol]
    assert not any(Matrix(lifted)*Matrix(w))
    assert smith(Matrix(lifted)) == (len(w)-1,[2])
    print('  complemented solutions',len(lifted),'Smith',smith(Matrix(lifted)))

def weight(h):
    if h in (1,2,4,8,16):
        W = eye(1)
        while W.rows<h:
            W = W.row_join(W).col_join(W.row_join(-W))
    else:
        assert h in (3,5,7,11,13)
        W = zeros(h+1)
        for i in range(h):
            W[h,i] = W[i,h] = 1
            for j in range(h):
                v = pow(i-j,(h-1)//2,h)
                W[i,j] = -1 if v == h-1 else v
    assert W.T*W == h*eye(W.rows)
    return W


def presentation(groups,b):
    # The finite tests use b <= 16 and an explicit split of the digits.
    digits=[]
    for g in groups:
        ds = []
        while g:
            ds.append(g%b)
            g //= b
        digits.append(ds)
    lengths = list(map(len,digits))
    flat = sum(digits,[])
    L = len(flat)
    rows = []
    size = 2*L
    def products(inp,h):
        nonlocal size
        W = weight(h)
        out = {}
        for i in range(0,len(inp),W.rows):
            ids = inp[i:i+W.rows]
            z = list(range(size,size+W.rows))
            size += len(z)
            for t,zt in enumerate(z):
                row = {x:-W[t,j] for j,x in enumerate(ids) if W[t,j]}
                row[zt]=1
                rows.append(row)
            for j,x in enumerate(ids):
                out[x] = {zt:W[t,j] for t,zt in enumerate(z) if W[t,j]}
        return out
    off=0
    nxt=[]
    for r in lengths:
        nxt += list(range(off,off+r-1))
        rows.append({L+j:1 for j in range(off,off+r)})
        off += r
    for i,D in products(nxt,b).items():
        D[i+1] = -1
        rows.append(D)
    for a in sorted(set(flat)):
        ids = [j for j,d in enumerate(flat) if d==a]
        split = [[],[1],[1,1],[1,2],[2,2],[2,3],[3,3],[3,4],
                 [4,4],[4,5],[5,5],[4,7],[5,7],[5,8],[7,7],[7,8]][a]
        assert sum(split) == a
        parts = [products(ids,h) for h in split]
        for j in ids:
            R = {j+L:-1}
            for D in parts:R.update(D[j])
            rows.append(R)
    assert size == len(rows)
    C = zeros(2*size)
    for i,R in enumerate(rows):
        for j,v in R.items():
            assert abs(v)==1
            C[i,j+(size if v<0 else 0)] = 1
        C[i+size,i]=C[i+size,i+size]=1
    assert smith(C) == (C.rows,list(groups))
    print('binary presentation, base',b,'order',C.rows,'Smith',smith(C))


def core(C):
    # Enumerate X and Z, the free integer coordinates in Eq. (3).
    d=C.rows
    assert all(C[i,i]==1 for i in range(d))
    supp=[{j for j in range(d) if C[i,j]} for i in range(d)]
    classes=[]
    for i in range(d):
        for I in classes:
            if not any(supp[i] & supp[k] for k in I):
                I.append(i)
                break
        else:
            classes.append([i])
    sols=[]
    for v in product([0,1],repeat=2*d):
        X,Z = v[:d],v[d:]
        Y = [X[i]+sum(Z[j]-X[j] for j in s) for i,s in enumerate(supp)]
        if not set(Y)<={0,1}:continue
        T=[sum(X[i] for i in I) for I in classes]
        S=[sum(Y[i] for i in I) for I in classes]
        Q=[a+b for a in T for b in S]
        u=list(X)+Y+list(Z)+T+S+Q
        if max(u)<=1:sols.append(u)
    r=len(sols[0])
    assert all(any(col) for col in zip(*sols))
    assert smith(Matrix(sols)) == (2*d,smith(C)[1])
    print('binary graph d =',d,'coordinates',r,'solutions',len(sols),
          'Smith',smith(Matrix(sols)))
    if d!=3:return
    # Recover an independent signed system from the displayed equations.
    l=len(classes)
    eq=[]
    for i in range(d):
        v = [0]*r
        v[d+i]=1
        for j in supp[i]:
            v[2*d+j]=-1
            if j!=i:v[j]=1
        eq.append(v)
    for off in [0,1]:
        for a,I in enumerate(classes):
            v=[0]*r
            v[3*d+off*l+a]=1
            for j in I:v[off*d+j]=-1
            eq.append(v)
    for a in range(l):
        for b in range(l):
            v=[0]*r
            v[3*d+2*l+l*a+b]=1
            v[3*d+a]=v[3*d+l+b]=-1
            eq.append(v)
    assert not any(Matrix(eq)*Matrix(sols).T)
    eq = [v + ([-1 if sum(v)>0 else 1]*abs(sum(v))) +
          [0]*(r-abs(sum(v))) for v in eq]
    for i in range(r+1,2*r):
        v=[0]*(2*r)
        v[r]=1
        v[i]=-1
        eq.append(v)
    n=4*r
    masks=[]
    def mask(S):
        z=[int(i in S) for i in range(n)]
        assert len(S)==2*r
        masks.append(z)
    base=set(range(r))
    def pairs(I):
        return {2*i+j for i in I for j in (0,1)}
    mask(pairs(base))
    for i in range(1,r):
        mask(pairs((base-{i})|{r}))
    for j in range(r,2*r):
        mask(pairs((base-{0})|{j}))
    for v in eq:
        assert sum(v)==0
        S={2*i+int(a<0) for i,a in enumerate(v) if a}
        fill=[i for i,a in enumerate(v) if not a][:r-len(S)//2]
        mask(S|pairs(fill))
    patterns=[[z for a in v+[0]*r for z in (a,1-a)] for v in sols]
    patterns += [[1-a for a in p] for p in patterns]
    assert Matrix(masks)*Matrix(patterns).T == r*ones(len(masks),len(patterns))
    rank = Matrix(masks+[[1]*n]).rank()-1
    assert rank == n-2*d-2
    diffs = Matrix([[x-y for x,y in zip(p,patterns[0])] for p in patterns])
    assert smith(diffs)==(2*d+1,[2])
    print('  balanced board n =',n,'independent queries',rank,
          'patterns',len(patterns),'answer',r,'Smith',smith(diffs))


def example_C(n):
    return Matrix(n,n,lambda i,j:int((i+1)%n!=j))


if __name__ == '__main__':
    check_examples()
    for cfg,base in [([2,6],4),([7,49],8),([15,255],16),([2,2,4,20],8)]:
        presentation(cfg,base)
    for C in [example_C(3),example_C(4),example_C(5),
              diag(example_C(3),example_C(3)),diag(example_C(3),example_C(4))]:
        core(C)
    compress()
