"""Rebuild the p=29 graph and recover its coordinates. Standard library only."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb

P, C = 29, 2
K = tuple(range(3))
H = (P-1)//2
SQ = {x*x % P for x in range(1,P)}
TWIST = {C:1, pow(C,-1,P):-1}


def bits(t):
    while t:
        b = t & -t
        yield b.bit_length()-1
        t -= b


def mask(items):
    return sum(1 << i for i in items)


def color(i,j):
    return int((i-j) % P in SQ)


def build():
    assert C not in SQ and len(TWIST) == 2
    V, ix = [], {}
    for i,j in combinations(range(P),2):
        for a,b in product(K,repeat=2):
            ix[i,j,a,b] = len(V)
            V.append(((i,a),(j,b)))
    def at(i,j,a,b):
        return ix[i,j,a,b] if i < j else ix[j,i,b,a]
    G = [0]*len(V)
    for u in range(P):
        for v in range(P):
            if not color(u,v):
                continue
            for w in range(P):
                if w == u or color(u,w):
                    continue
                delta = TWIST.get((w-u)*pow(v-u,-1,P) % P, 0)
                for x,y,z in product(K,repeat=3):
                    a, b = at(u,v,x,y), at(u,w,(x+delta)%3,z)
                    G[a] |= 1 << b
                    G[b] |= 1 << a
    return G,V


def components(G):
    free = (1 << len(G))-1
    pieces=[]
    while free:
        todo = free & -free
        seen = 0
        while todo:
            bit = todo & -todo
            todo -= bit
            seen |= bit
            todo |= G[bit.bit_length()-1] & ~seen
        pieces.append(seen)
        free &= ~seen
    return pieces


def recover(G,V):
    n = len(V)
    assert n == 3654 and len(components(G)) == 1
    assert {x.bit_count() for x in G} == {84}
    assert all(i != j and ((G[j]>>i)&1) for i,x in enumerate(G) for j in bits(x))
    print("Vertices, edges, common degree",n, sum(z.bit_count() for z in G)//2,84)
    R = [0]*n
    # Compute the threshold relation from the adjacency bitsets only.
    low, high, counts = 1000, 0, Counter()
    for i,x in enumerate(G):
        for j in range(i):
            k = (x & G[j]).bit_count()
            counts[k] += 1
            if k >= 14:
                R[i] |= 1 << j
                R[j] |= 1 << i
                low = min(low,k)
            else:
                high = max(high,k)
    assert sum(counts.values()) == comb(n,2)
    parts = components(R)
    assert len(parts)==2 and {x.bit_count() for x in parts} == {n//2}
    assert all(G[i]&part == 0 for part in parts for i in bits(part))
    print("Pairs checked",sum(counts.values()),"  low-side maximum, high-side minimum",high,low)
    # For each edge of the relation, retain endpoints and the common
    # neighbors that are in a 4-clique through this edge. A triangle whose
    # underlying edges have three different centers cannot extend to four.
    stars = set()
    for i,x in enumerate(R):
        for j in bits(x & ((1 << i)-1)):
            z = x & R[j]
            # Two common neighbors are adjacent if they extend the edge
            # to a clique of size four.
            S = z
            for w in bits(z):
                if not (z & R[w]):
                    S ^= 1 << w
            S |= (1 << i) | (1 << j)
            assert S.bit_count() == 3*H
            stars.add(S)
    assert len(stars) == 6*P
    for s in stars:
        assert all((s & R[i]) == (s ^ (1 << i)) for i in bits(s))
    red = [s for s in stars if s & parts[1]]
    blue = [s for s in stars if s & parts[0]]
    assert len(red) == len(blue) == 3*P
    paired = []
    for s in red:
        vals = sorted((sum((G[i]&t).bit_count() for i in bits(s)), t) for t in blue)
        assert vals[-1][0] == 9*H*(H-2) and vals[-2][0] <= 27*H
        paired.append(s | vals[-1][1])
    assert len({a & parts[0] for a in paired}) == 3*P
    classes = {tuple(j for j,y in enumerate(paired) if x==y or x&y==0)
               for x in paired}
    assert len(classes)==P and all(len(c)==3 for c in classes)
    # The recovered components need only agree with the input up to swapping.
    assert {mask(i for i,(x,y) in enumerate(V) if color(x[0],y[0])==j)
            for j in range(2)} == set(parts)
    assert all(not (paired[i]&paired[j]) for s in classes for i,j in combinations(s,2))
    assert {mask(i for a in c for i in bits(paired[a])) for c in classes} == {
        mask(i for i,(x,y) in enumerate(V) if u in (x[0],y[0])) for u in range(P)}
    # Compare the recovered stars to the original labels only after recovery.
    expected={mask(i for i,entry in enumerate(V) if (u,a) in entry)
              for u in range(P) for a in K}
    assert expected==set(paired)
    assert sum(1 for s,t in combinations(paired,2) if s&t)==n
    assert all((s&t).bit_count() <= 1 for s,t in combinations(paired,2))
    print("Recovered stars, matched pairs, coordinate classes",len(stars),len(paired),len(classes))


def normalized_base_group():
    """Enumerate color-preserving base maps fixing 0 and 1 by backtracking."""
    # After affine normalization, a color-reverser also preserves colors.
    count = calls = 0
    def visit(mapping):
        nonlocal count,calls
        calls += 1
        if len(mapping) == P:
            count += 1
            assert all(x == y for x,y in mapping.items())
            return
        free = set(range(P)) - set(mapping.values())
        best = None
        for x in range(P):
            if x in mapping:
                continue
            allowed = [y for y in free if all(color(x,i) == color(y,j)
                                               for i,j in mapping.items())]
            if not allowed:
                return
            if best is None or len(allowed) < len(best[1]):
                best = (x,allowed)
        x,allowed = best
        for y in allowed:
            mapping[x] = y
            visit(mapping)
            del mapping[x]
    visit({0:0,1:1})
    assert count == 1
    print("Normalized base maps, search nodes",count,calls)
    # Check the lift rule of every affine multiplier on every ordered
    # pair of opposite-colored directions. The translation cancels.
    for m in range(1,P):
        for a in SQ:
            for b in set(range(1,P))-SQ:
                r = b*pow(a,-1,P) % P
                forward = m in SQ
                u,v = (m*a,m*b) if forward else (m*b,m*a)
                assert u%P in SQ and v%P not in SQ
                s = v*pow(u,-1,P) % P
                assert TWIST.get(s,0) == (1 if forward else -1)*TWIST.get(r,0)
    labels = [z for z in permutations(K) if all((z[(j+1)%3]-z[j])%3==1 for j in K)]
    assert len(labels)==3
    stable = Counter()
    for m in range(1,P):
        for b in range(P):
            q = [(m*x+b)%P for x in range(P)]
            stable[sum({q[x],q[y]}=={x,y} for x,y in combinations(range(P),2))]+=1
    assert stable == {comb(P,2):1,H:P,0:P*(P-1)-1-P}
    print("Stable edge counts and affine multiplicities",sorted(stable.items()))
    print("Group order from recovered coordinates",len(labels)**P*P*(P-1))


def check():
    recover(*build())
    normalized_base_group()


if __name__ == "__main__":
    check()
