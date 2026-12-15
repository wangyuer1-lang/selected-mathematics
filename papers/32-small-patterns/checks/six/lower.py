"""Check the lower-bound file by a vertex cover expansion independent of the search."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product,permutations
from math import factorial,gcd,comb
from pathlib import Path
from csv import DictReader
def delete(rows,i):
    t=(1<<i)-1
    return tuple((r&t)|((r>>1)&~t) for j,r in enumerate(rows) if j!=i)

def relabel(g,seq):
    return tuple(sum((g[i]>>j&1)<<k for k,j in enumerate(seq))for i in seq)
@lru_cache(None)
def canon(g):
    # Exact canonical adjacency. Every branch ends with a relabelling.
    if len(g)<2:return g
    def rec(L):
        while True:
            masks=[sum(1<<v for v in b)for b in L]
            new=[]
            for b in L:
                D=defaultdict(list)
                for v in b:D[tuple((g[v]&t).bit_count()for t in masks)].append(v)
                new.extend(D[t]for t in sorted(D))
            if len(new)==len(L):break
            L=new
        for i,b in enumerate(L):
            if len(b)==1:continue
            reps=[]
            for v in b:
                if all((g[v]^g[w])&~((1<<v)|(1<<w))for w in reps):reps.append(v)
            if len(reps)==1:continue
            return min(rec(L[:i]+[[v],[w for w in b if w!=v]]+L[i+1:]) for v in reps)
        return relabel(g,sum(L,[]))
    return rec([list(range(len(g)))])
@lru_cache(None)
def words(rows):
    if not rows:return {0:1}
    counts=Counter()
    reps=Counter((r.bit_count(),canon(delete(rows,i)))for i,r in enumerate(rows))
    for (a,u),v in reps.items():
        for w,k in words(u).items():counts[w*16+a]+=k*v
    return dict(counts)
def union(blocks):
    out=[]
    for b in blocks:
        i=len(out)
        out.extend(r<<i for r in b)
    return tuple(out)

@lru_cache(None)
def edges(n):
    return tuple((1<<i)|(1<<j)for j in range(1,n)for i in range(j))
def unpack(n,mask):
    adj=[0]*n
    for j,e in enumerate(edges(n)):
        if mask>>j&1:
            i,k=(e&-e).bit_length()-1,e.bit_length()-1
            adj[i]|=1<<k
            adj[k]|=1<<i
    return tuple(adj)
def connected_rows(H):
    z=1
    while True:
        a=z
        for j,r in enumerate(H):
            if a>>j&1:z|=r
        if a==z:return a+1==1<<len(H)
@lru_cache(None)
def allowed(n,d):
    """Unordered lists of block vertex masks, still distinguishing equal slots."""
    bags=[[]for i in range(n+1)]
    for m in range(1,1<<n):
        ix=sum(1<<j for j,e in enumerate(edges(n)) if e&m==e)
        bags[m.bit_count()].append((m,ix))
    E=(1<<n)-1
    out=[]
    def rec(order,left,v,arc,rem):
        if not left:
            if v!=E:return
            a=len(order)
            den=1
            for c in Counter(order).values():den*=factorial(c)
            factor=(-1)**(a-1)*factorial(a-1)*120//den
            assert factor*den==(-1)**(a-1)*factorial(a-1)*120
            out.append((arc,tuple(order),factor))
            return
        if left<2 or len(order)==d-n+1:return
        for size in range(rem,min(n,left)+1):
            if left-size==1:continue
            for x,b in bags[size]:
                if order and size==rem and x<order[-1][0]:continue
                if (v|x).bit_count()+left-size<n:continue
                rec(order+[(x,b)],left-size,v|x,arc|b,size)
    rec([],d,0,0,2)
    return out
@lru_cache(None)
def vertex_set(n,m):
    v=0
    while m:
        a=m&-m
        v|=edges(n)[a.bit_length()-1]
        m-=a
    return v
@lru_cache(None)
def piece(n,m):
    H=unpack(n,m)
    return canon(relabel(H,[i for i,r in enumerate(H) if r]))
def expansion(n,m,d):
    """120 times the sum over covers. The product of 1..5 clears denominators."""
    if n==d:
        yield canon(unpack(n,m)),120
        return
    for arc,slots,factor in allowed(n,d):
        if m&~arc:continue
        shared=[]
        masks=[]
        once=0
        for _,b in slots:
            z=b&m
            if not z:break
            shared.append(z&once)
            once|=z
            masks.append(z)
        if len(masks)!=len(slots):continue
        dup=0
        for z in shared:dup|=z
        choices=[]
        while dup:
            a=dup&-dup
            places=[k for k,u in enumerate(masks)if u&a]
            c=[]
            for k in places:masks[k]^=a
            for t in range(1,1<<len(places)):
                c.append(tuple((k,a) for i,k in enumerate(places) if t>>i&1))
            choices.append(c)
            dup-=a
        for assignment in product(*choices):
            Z=masks.copy()
            for changes in assignment:
                for k,u in changes:Z[k]|=u
            if all(vertex_set(n,r)==x for r,(x,_)in zip(Z,slots)):
                yield canon(union(sorted(piece(n,r)for r in Z))),factor
def cycle6(n,m):
    if n!=6:return 0
    h=unpack(n,m)
    return (-1)**(m.bit_count()-6)*sum(all(h[P[i]]>>P[i-1]&1 for i in range(n))
            for P in permutations(range(n)))//12

def check(filename='witness.csv',D=10):
    data=[]
    with (Path(__file__).resolve().parent/filename).open(encoding='utf-8-sig')as f:
        for row in DictReader(f):
            n,m,a=map(int,[row['vertices'],row['mask'],row['coefficient']])
            assert 6<=n<=D and a and 0<m<1<<comb(n,2)
            assert connected_rows(unpack(n,m))
            data.append((n,m,a))
    print('Nonzero signed terms',len(data),'orders',sorted(Counter(n for n,m,a in data).items()))
    assert gcd(*(a for n,m,a in data))==1
    N=sum(n*abs(a)*(1<<(m.bit_count()-1))for n,m,a in data)
    L=sum(abs(a)*(1<<(m.bit_count()-1))for n,m,a in data)
    delta=sum(a*cycle6(n,m)for n,m,a in data)
    print('Uncancelled vertex count per graph',N)
    print('Summands per graph',L)
    print('Induced six-cycle difference',delta)
    assert delta=={7:1,8:1,10:4}[D]
    assert all(m.bit_count()=={7:7,8:8,10:9}[D] for n,m,a in data if n==6)
    assert len(set((n,m)for n,m,a in data))==len(data)
    assert any(n==6 for n,m,a in data)
    for d in range(6,D+1):
        total=0
        T=Counter()
        for n,m,a in data:
            if n<=d:
                for q,c in expansion(n,m,d):
                    total+=1
                    T[q]+=c*a
        Z=defaultdict(Counter)
        for q,v in T.items():
            if v:
                e=sum(map(int.bit_count,q))//2
                for w,c in words(q).items():Z[e][w]+=v*c
        fail=sum(sum(v!=0 for v in A.values())for A in Z.values())
        print('length',d,'expansion terms',total,'graphs after grouping',sum(v!=0 for v in T.values()),
              'words checked',sum(map(len,Z.values())),'failures',fail,flush=True)
        assert fail==0
        words.cache_clear()
        canon.cache_clear()
if __name__=='__main__':
    check('through7.csv',7)
    check('through8.csv',8)
    check()
