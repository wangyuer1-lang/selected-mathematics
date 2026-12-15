"""Exact Python check for 02_Branches.tex. Only the standard library is used."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, prod


@lru_cache(None)
def parts(n, lo):
    if not n:
        return ((),)
    return tuple((a,) + rest for a in range(lo, n + 1)
                 for rest in parts(n - a, a))


@lru_cache(None)
def sides(n):
    return tuple((a,b) for i in range(n+1)
                 for a in parts(i,1) for b in parts(n-i,2))


def degree(side):
    a,b = side
    return len(a) + 2*len(b)


def families(n):
    # Canonical parameters: path, cycle, unique center or two unordered centers
    yield ('P',), [(i,i+1) for i in range(n-1)]
    if n >= 3:
        yield ('C',), [(i,(i+1)%n) for i in range(n)]
    for side in sides(n-1):
        if degree(side) >= 3:
            yield ('R',side), edges((side,),())
    for t in range(n-1):
        for ls in parts(t,1):
            for use_edge in (0,1):
                p = len(ls)+use_edge
                if not p:
                    continue
                for i in range(n-1-t):
                    for a in sides(i):
                        if degree(a)+p < 3:
                            continue
                        for b in sides(n-2-t-i):
                            if a > b or degree(b)+p < 3:
                                continue
                            links = (0,)*use_edge + ls
                            yield ('B',a,b,links), edges((a,b),links)


def edges(roots, links):
    es = []
    next_v = len(roots)

    def chain(u,l,v=None):
        nonlocal next_v
        path = [u]+list(range(next_v, next_v + l))
        next_v += l
        if v is not None:
            path.append(v)
        es.extend(zip(path,path[1:]))
    for i,(arms,loops) in enumerate(roots):
        for l in arms:
            chain(i,l)
        for l in loops:
            chain(i,l,i)
    for l in links:
        chain(0,l,1)
    return es


def words(n,es):
    masks = [0]*n
    for u,v in es:
        assert u != v and not ((masks[u] >> v) & 1)
        masks[u] |= 1 << v
        masks[v] |= 1 << u
    table = [{b'':1}]
    for s in range(1,1<<n):
        w = defaultdict(int)
        u = s
        while u:
            j = u & -u
            u ^= j
            last = bytes([(masks[j.bit_length()-1] & s).bit_count()])
            for a,count in table[s^j].items():
                w[a+last] += count
        table.append(w)
    assert sum(table[-1].values()) == factorial(n)
    return table[-1]


def comm(A,B):
    ans = Counter()
    for a,q in A.items():
        for b,r in B.items():
            ans[a+b] += q*r
            ans[b+a] -= q*r
    return {w:k for w,k in ans.items() if k}


def unit(a):
    return {bytes([a]):1}


@lru_cache(None)
def U(j):
    return unit(0) if j == 1 else comm(U(j-1),unit(1))


def test_projection(w,side):
    # Explicit Lie expansion. Compare the predicted coefficients for every
    # partition of the correct size into the specified number of parts.
    arms,loops = side
    r = degree(side)
    ns = arms + loops
    N,s = sum(ns),len(ns)
    count = 0
    for h in range(3):
        expected = Counter()
        for indices in combinations_with_replacement(range(len(arms)),h):
            left = list(ns)
            for j in indices:
                left[j] -= 1
            if min(left) > 0:
                m = tuple(sorted(left))
                expected[m] += factorial(h)//prod(factorial(c) for c in Counter(indices).values())
        for m in parts(N-h,1):
            if len(m)!=s:
                continue
            L=unit(r)
            for i in reversed(m):
                L=comm(U(i),L)
            for _ in range(h):
                L=comm(unit(1),L)
            got=sum(w.get(k,0)*v for k,v in L.items())
            target=(-1)**h * 2**(N-h-s) * prod(factorial(c) for c in Counter(m).values()) * expected[m]
            assert got==target,(side,h,m,got,target)
            count+=1
    return count


def main(limit=9):
    from time import perf_counter
    start=perf_counter()
    checked=graphs=0
    for n in range(1,limit+1):
        seen={}
        counts=Counter()
        for key,es in families(n):
            w=words(n,es)
            if key[0]=='R':
                checked += test_projection(w,key[1])
            fingerprint=tuple(sorted(w.items()))
            assert fingerprint not in seen, (key,seen.get(fingerprint))
            seen[fingerprint]=key
            graphs += 1
            counts[key[0]]+=1
        print('n',n,'graphs',len(seen),'classes',dict(counts),
              'cumulative Lie tests',checked,'seconds',round(perf_counter()-start,2),flush=True)
    print('Total graphs',graphs,'total Lie tests',checked)


if __name__ == '__main__':
    main()
