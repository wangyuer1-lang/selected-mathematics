"""Construct the exact width-three systems through N=8, then test all partitions."""
from functools import cache
from itertools import combinations, product
from math import comb
from collections import Counter
assert __debug__


def minimum(n,h):
    e = [0,2,4] if h*(n-1)%2 == 0 else [n//2+i for i in range(3)]
    z, = [x for x in e if (h*comb(n,2)+x)%3==0]
    return z


def make(n,r,edges,trips):
    # For r=-1, decompose a packing. Otherwise find the covering with exact pair counts.
    q=minimum(n,r)
    extra=Counter()
    if r*(n-1)%2:
        start=0
        if q==n//2+1:
            extra.update([(0,1),(0,2),(0,3)])
            start=4
        extra.update((i,i+1) for i in range(start,n,2))
        if q==n//2+2:
            extra[(0,1)]+=2
    elif q==2:
        extra[(0,1)]=2
    elif q==4:
        extra.update([(0,1),(1,2),(2,3),(0,3)])
    assert sum(extra.values())==q
    target=tuple(abs(r+extra[e]) for e in edges)
    if r==-1:assert all(v in (0,1) for v in target)
    masks=[tuple(edges.index(e) for e in combinations(t,2)) for t in trips]
    choices=[[j for j,x in enumerate(masks) if i in x]for i in range(len(edges))]
    @cache
    def decompose(rem):
        if not any(rem):return ()
        def allowed(i):return [j for j in choices[i] if all(rem[h] for h in masks[j])]
        cand=min((allowed(i) for i,a in enumerate(rem) if a),key=len)
        cand.sort(key=lambda j:-sum(rem[i] for i in masks[j]))
        for j in cand:
            nxt=list(rem)
            for h in masks[j]:nxt[h]-=1
            rest=decompose(tuple(nxt))
            if rest is not None:return (j,)+rest
        return None
    dec=decompose(target)
    assert dec is not None,(n,r,extra)
    return Counter(dec)


def main():
    tested=0
    for n in range(4,9):
        edges=list(combinations(range(n),2))
        triples=list(combinations(range(n),3))
        residual={r:make(n,r,edges,triples) for r in range(-1,n-3)}
        # Restricted growth strings represent each unordered partition exactly once.
        cuts=[tuple(j for j,t in enumerate(triples) if len({a[i] for i in t})==3)
              for a in product(range(3),repeat=n)
              if a[0]==0 and len(set(a))==3 and a.index(1)<a.index(2)]
        assert len(cuts)==(3**n-3*2**n+3)//6
        for h in range(n-3,4*(n-2)+1):
            t,r=divmod(h,n-2)
            if r==n-3:t,r=t+1,-1
            mult=[t+(1 if r>=0 else -1)*residual[r][j]for j in range(len(triples))]
            assert min(mult)>=0
            assert sum(mult)*3==h*len(edges)+minimum(n,h)
            assert min(sum(mult[j] for j in cut)for cut in cuts)>=h
            tested+=1
        print("N",n,"nonempty three-partitions",len(cuts),"h",n-3,"through",4*(n-2))
    print("Exact range constructions checked:",tested)

if __name__=='__main__':
    main()
