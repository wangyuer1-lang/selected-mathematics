"""Exact integer checks for parity decks. The base is a list of edges."""
from itertools import product, combinations
from collections import Counter
import numpy as np
def graph(B, t):
    E=B
    A={x:[k for k,e in enumerate(E) if x in e]
       for x in sorted(set(sum(E,())))}
    V=[(x,dict(zip(a,p))) for x,a in A.items()
       for p in product([-1,1],repeat=len(a))
       if p.count(-1)%2==0]
    M=np.zeros((len(V),len(V)),dtype=np.int64)
    for i,(x,p) in enumerate(V):
        for j,(y,q) in enumerate(V[:i]):
            if x==y:continue
            for k in set(p)&set(q):
                M[i,j]=M[j,i]=(p[k]*q[k]==(t if k==0 else 1))
    return M
def sub(A,U):
    return A[np.ix_(U,U)]
def edges(A,k):
    return Counter(int(sub(A,U).sum())//2 for U in
           combinations(range(len(A)),k))
def char(A):
    n=len(A);T=np.eye(n,dtype=object); out=[]
    for k in range(1,n+1):
        T=A@T
        c,r=divmod(-T.trace(),k);assert r==0
        out.append(c)
        T.flat[::n+1]+=c
    return tuple(out)
def deck(A,r):
    n=len(A); J=np.ones_like(A)-np.eye(n,dtype=int)
    return Counter((char(sub(A,U)),char(sub(J-A,U)))
          for U in combinations(range(n),n-r))

from math import comb, factorial, prod


def partitions(n, least=1):
    if n == 0:
        yield ()
    for i in range(least, n+1):
        for rest in partitions(n-i, i):
            yield (i,) + rest


def checkwalks(A, C, q, r, chains, beta, leaves):
    tests = [p for h in range(q) for p in partitions(h)] + [tuple(chains)]
    delta = [0]*len(tests)
    for M, sign in ((A, 1), (C, -1)):
        for U in combinations(range(len(M)),len(M)-r):
            card = sub(M,U).astype(object)
            x = np.ones(len(U),dtype=object)
            W = [len(U)]
            for _ in range(q):
                x = card @ x
                W.append(int(x.sum()))
            for i, pattern in enumerate(tests):
                delta[i] += sign * prod(W[h] for h in pattern)
    assert all(val == 0 for val in delta[:-1])
    predicted = 2**(beta+len(chains)) * (-1)**leaves * prod(
        factorial(m) for m in Counter(chains).values())
    assert delta[-1] == predicted, delta
    return (len(tests)-1, predicted)


def run(B, chains):
    A,C=[graph(B,t) for t in [1,-1]]
    d=Counter(sum(B,()))
    k=len(d)
    r=sum(x>=3 for x in d.values())
    m=len(B)
    beta=m-k+1
    leaves=sum(x==1 for x in d.values())
    assert len(A)+2-2*k-r == 2*beta+sum(2**(x-1)-x-1 for x in d.values() if x>=3)
    z=edges(A,k)
    z.subtract(edges(C,k))
    expected = [2**beta*(-1)**(m-j)*comb(m,j) for j in range(m+1)]
    assert [z[j] for j in range(m+1)] == expected
    assert not any(v for j,v in z.items() if j>m)
    assert edges(A,k-1)==edges(C,k-1)
    for a in range(r):
        assert deck(A,a)==deck(C,a)
    P=deck(A,r)
    Q=deck(C,r)
    assert P!=Q
    changes=sum((P-Q).values())
    if B==T:
        assert changes==16 and int(A.sum())==38
        assert np.sum(np.abs(A-C))==4
        moved=B[3:4]+B[:3]+B[4:]
        U,V=[graph(moved,t) for t in [1,-1]]
        assert np.array_equal(U@U,V@V)
    if chains is not None:
        assert sum(chains)==m and len(chains)==r+leaves-1+beta
        checks=checkwalks(A,C,m,r,chains,beta,leaves)
    else:
        assert all(x==2 for x in d.values())
        checks='cycle'
    print("n, k, r",len(A),k,r,"edge differences",expected,"paired replacements",changes,
          "short products and first difference",checks)


T=[(0,1),(1,2),(2,3),(2,4),(4,5),(4,6)]
run(T,[2,1,1,1,1])
run([(0,1),(1,2),(2,0)],None)
run([(0,1),(1,2),(2,0),(0,3)],[3,1])
run([(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)],[3,3])
run([(0,1),(0,2),(1,2),(0,3),(1,4),(2,5)],[1,1,1,1,1,1])
run([(0,1),(1,2),(2,3),(3,0),(0,4),(2,5)],[2,2,1,1])
run([(0,1),(1,2),(2,3)],[3])
run([(0,1),(0,2),(0,3)],[1,1,1])
run([(0,1)],[1])
