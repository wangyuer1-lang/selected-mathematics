"""Deterministic finite checks of the conditional counting paper. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import comb, factorial, log2, pi, cos
from cmath import exp
from random import Random
from sys import version

def rank_moment(r,n,seed):
    rng=Random(seed)
    D={x:rng.choice([-1,1]) for x in product(range(n),repeat=r) if rng.random()<.7}
    G={x:d for x,d in D.items() if rng.random()<.6}
    assert G
    # The full random differences z_j are sampled exactly with weights 1,2,1.
    denom=4**((r-1)*n)
    tot=tot2=0
    right=[0.0]*3
    theta=[1/13,.25,.5]
    for z in product([-1,0,1],repeat=(r-1)*n):
        weight=1<<z.count(0)
        a=[0]*n;b=[0]*n
        for x,d in D.items():
            y=d
            for j,i in enumerate(x[:-1]):y*=z[j*n+i]
            a[x[-1]]+=y
            if x in G:b[x[-1]]+=y
        v=sum(s*t for s,t in zip(a,b))
        tot+=weight*v;tot2+=weight*v*v
        for l,t in enumerate(theta):
            val=1
            for y in a:val*=abs(cos(pi*t*y))
            right[l]+=weight*val
    mean=F(tot,denom)
    var=F(tot2,denom)-mean**2
    assert mean==F(len(G),1<<(r-1))
    # Recompute the exact variance by centered-pair orthogonality.
    exact=F(0);upper=0
    for mask in range(1,1<<(r-1)):
        S=[j for j in range(r-1) if (mask>>j)&1]
        L=[j for j in range(r) if j not in S]
        P=Counter()
        for x,d in D.items():
            for y,u in G.items():
                if all(x[j]==y[j] for j in L):
                    P[tuple((x[j],y[j]) for j in S)]+=d*u
        merged=Counter()
        for k,v in P.items():merged[tuple(tuple(sorted(l)) for l in k)]+=v
        # Variance of centered z_i z_j equals 1/4 also when i=j.
        exact+=F(sum(v*v for v in merged.values()),4**(r-1))
        a=Counter(tuple(x[j] for j in S) for x in G)
        b=Counter(tuple(x[j] for j in L) for x in G)
        p2=sum(x*x for x in P.values())
        assert p2<=len(D)*max(a.values())*max(b.values())
        upper+=p2*(1<<len(S))
    assert exact==var and var<=F(upper,4**(r-1))
    # Independent box enumeration for the characteristic function.
    counts=Counter()
    masks={sum(1<<(i*n+j) for i,j in enumerate(x)):v for x,v in D.items()}
    for bits in range(1<<(n*r)):
        counts[sum(v for m,v in masks.items() if m&bits==m)]+=1
    assert max(counts.values())<=(1<<(n*r))-(1<<(n*r-r))
    for t,b in zip(theta,right):
        left=abs(sum(exp(2j*pi*t*v)*amt for v,amt in counts.items())/(1<<(n*r)))
        assert left**(1<<(r-1))<=b/denom+1e-10
    print('r n |D| |G| mean variance max_atom',r,n,len(D),len(G),mean,var,F(max(counts.values()),1<<(n*r)))

def block(v):
    hist=Counter()
    for b in range(1<<v):
        hist[(b&((1<<(v//2))-1)).bit_count()-(b>>(v//2)).bit_count()]+=1
    hits=sum(a*b for x,a in hist.items() for y,b in hist.items() if x*y==0)
    p=F(comb(v,v//2),1<<v)
    assert F(hits,1<<(2*v))==2*p-p*p
    print('block atom',v,F(hits,1<<(2*v)))

def powers(X):
    Y=X
    while True:
        yield Y
        if Y==0:break
        Y=(Y-1)&X

def table_bits(rows,n):
    return sum(1<<(i*n+j) for i,j in rows)

def regular(n,d,m,seed):
    labels=range(n)
    C=[]
    for opts in product(tuple(combinations(labels,d)),repeat=n):
        if all(sum(j in block for block in opts)==d for j in labels):
            C.append(table_bits(((i,j) for i,k in enumerate(opts) for j in k),n))
    rng=Random(seed)
    queries=[]
    for _ in range(m):
        x=rng.randrange(1<<n);y=rng.randrange(1<<n)
        queries.append(table_bits(((i,j) for i,j in product(labels,repeat=2)
                          if (x>>i)&1 and (y>>j)&1),n))
    outputs={X:tuple((X&q).bit_count() for q in queries) for X in C}
    Fd=defaultdict(list)
    for X,Q in outputs.items():Fd[Q].append(X)
    before=Counter(P for X in C for P in powers(X))
    after=Counter((P,outputs[X]) for X in C for P in powers(X))
    assert sum(before.values())==sum(after.values())==len(C)*(1<<(n*d))
    tally=Counter()
    for X in C:
        L=Fd[outputs[X]]
        changes=[(X&~Y).bit_count() for Y in L if Y!=X]
        D=min(changes,default=n*d+1)
        amin=n*d
        last_bad=-1
        for P in powers(X):
            assert before[P]>=after[P,outputs[X]]==sum((Y&P)==P for Y in L)
            if after[P,outputs[X]]==1:amin=min(amin,P.bit_count())
            else:last_bad=max(last_bad,P.bit_count())
        assert last_bad+1==n*d-D+1 and amin<=last_bad+1
        if not changes:assert amin==0
        tally[len(L),D,amin,last_bad+1]+=1
    if d==1:
        assert len(C)==factorial(n)
        assert all(before[P]==factorial(n-P.bit_count()) for P in before)
    print('n d m prior outputs disclosures oracle_tests',n,d,m,len(C),len(Fd),len(before),sum(before.values()))
    print('mean L,D,Tmin,Tall',*(str(F(sum(q[i]*w for q,w in tally.items()),len(C))) for i in range(4)))
    print('truths with unequal two disclosure costs',sum(w for q,w in tally.items() if q[2]!=q[3]))

def margins(n,r,M):
    rows=list(product(range(n),repeat=r))
    freq=Counter()
    for X in combinations(rows,M):
        freq[tuple(tuple(sum(x[j]==a for x in X) for a in range(n)) for j in range(r))]+=1
    target=((M//n,)*n,)*r
    assert freq[target]==max(freq.values())
    assert freq[target]*(comb(M+n-1,n-1)**r)>=comb(n**r,M)
    events=0
    for c,k in freq.items():
        for j in range(r):
            for a,b in permutations(range(n),2):
                if c[j][a]-c[j][b]>=2:
                    tmp=list(c[j]);tmp[a]-=1;tmp[b]+=1
                    assert freq[c[:j]+(tuple(tmp),)+c[j+1:]]>=k
                    events+=1
    print('margin check n r M tables types regular comparisons',n,r,M,sum(freq.values()),len(freq),freq[target],events)

def heavy():
    # A small cutoff 2 is used only to test the decomposition for every answer.
    X=[(0,0,0),(0,0,1),(0,0,2),(0,1,0),(1,1,2),(1,2,1),(2,0,2)]
    c=Counter()
    for x in X:
        for mask in range(8):
            key=sum(1<<(3*j+i) for j,i in enumerate(x) if (mask>>j)&1)
            c[key]+=1
    squares=0
    for b in range(1<<9):
        q=sum(all((b>>(3*j+x[j]))&1 for j in range(3)) for x in X)
        mono=lambda key: (-1)**((key&~b).bit_count())
        hi=sum(mono(key)*d for key,d in c.items() if d>2)
        res=sum(mono(key)*d for key,d in c.items() if d<=2)
        assert hi+res==8*q
        squares+=res*res
    assert squares==512*sum(d*d for d in c.values() if d<=2)
    print('heavy/light cells','#heavy',sum(d>2 for d in c.values()),'light variance',squares//512)

if __name__=='__main__':
    print('Python',version.split()[0])
    for r,n in [(2,5),(3,4),(4,3),(5,2)]:
        rank_moment(r,n,4885+r)
    for v in (2,4,8,12,16):block(v)
    heavy()
    regular(4,2,4,7101)
    regular(6,1,6,7102)
    margins(4,2,8)
    margins(3,3,3)
    margins(2,4,6)
    print('All checks passed.')
