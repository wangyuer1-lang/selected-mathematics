"""Small exact tests of the compression arguments in the binary size proof.

Enumerate single-coordinate subgroups directly, with the two block sums
of imaginary parts required to vanish. Exhaustively test the one-letter
energy calculation, the two-letter orthogonality step and the common
isotropic dimension. At most four single coordinates are used.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from functools import lru_cache

from phase_lattice import hnf


def check(ok,*args):
    if not ok:
        raise AssertionError(args)


def add(x,y):
    return tuple((a+b)%4 for a,b in zip(x,y))


def sub(x,y):
    return tuple((a-b)%4 for a,b in zip(x,y))


def length(x):
    return sum(min(t,4-t) for t in x)


def unit(n,i):
    return tuple(int(i==j) for j in range(n))


def groups(zero,valid):
    # Grow each subgroup by a cyclic factor. Prefix rejection uses only
    # the defining imaginary-part condition, not character classification.
    init = frozenset([zero])
    pending = [init]
    seen = {init}
    while pending:
        H = pending.pop()
        yield H
        for x in valid-H:
            twice = add(x,x)
            K = H.union(add(x,y) for y in H)
            if twice not in H:
                K = K.union(add(twice,y) for y in K)
            if K.issubset(valid) and K not in seen:
                seen.add(K)
                pending.append(K)


def classes(H,d,split):
    buckets = defaultdict(list)
    for j in range(d):
        s = tuple(x[j] for x in H)
        t = tuple(-z%4 for z in s)
        buckets[j<split,min(s,t)].append(j)
    minimal,other = [],[]
    for (_,s),axes in buckets.items():
        if all(z%2==0 for z in s):
            q = 2
        else:
            q = 4
            keys = Counter(tuple(x[j] for x in H) for j in axes)
            check(keys[s]==keys[tuple(-z%4 for z in s)],H,split,axes)
        if len(axes)==q//2:
            minimal.append(tuple(axes))
        else:
            other.extend(axes)
    # Try the best subcollection by enumeration, without pivot reduction.
    fixing = [x for x in H if all(x[j]==0 for j in other)]
    best = ()
    for m in range(len(minimal)+1):
        for chosen in combinations(range(len(minimal)),m):
            n = sum(len(minimal[i]) for i in chosen)
            image = {tuple(x[minimal[i][0]] for i in chosen) for x in fixing}
            if len(image)==2**n and n>=sum(len(minimal[i]) for i in best):
                best = chosen
    return minimal,best


def embedding(x):
    return tuple(v for j in x for v in ((1,0),(0,1),(-1,0),(0,-1))[j])


def test(d,split,counts):
    values = tuple(product(range(4),repeat=d))
    zero = (0,)*d
    def sums(x):
        z = [(0,1,0,-1)[t] for t in x]
        return sum(z[:split]),sum(z[split:])
    def cost(x):
        return sum(map(abs,sums(x)))
    table = {x:cost(x) for x in values}
    valid = {x for x in values if not table[x]}
    for raw in groups(zero,valid):
        H = tuple(sorted(raw))
        counts['subgroups with split counted separately'] += 1
        axes,pivots = classes(H,d,split)
        common_rank = len(hnf(list(map(embedding,H))))
        defect = d-len(H).bit_length()+1
        check(0<=defect<=d and d-defect<=common_rank<=d)
        check(sum(len(axes[i]) for i in pivots)>=d-2*defect)
        @lru_cache(None)
        def worst(z):
            return max(table[add(z,c)] for c in H)
        choices = defaultdict(list)
        for z in values:
            if worst(z)>1:
                continue
            counts['admissible one-letter vectors'] += 1
            weights = [sum(z[i] for i in a)%(2*len(a)) for a in axes]
            check(sum(min(y,2*len(a)-y) for a,y in zip(axes,weights))<=1,H,z)
            for a,y in zip(axes,weights):
                # Mean square of this minimal class.
                s = sum(sum((0,1,0,-1)[(z[i]+c[i])%4] for i in a)**2 for c in H)
                check(s==len(H)*min(y,2*len(a)-y))
            for i in pivots:
                if weights[i]==1:
                    res = sub(z,unit(d,axes[i][0]))
                    check(worst(res)==0)
                    choices[i].append((z,res))
        for i,j in combinations(pivots,2):
            for (x,r),(y,s) in product(choices[i],choices[j]):
                if worst(sub(x,y))<=2:
                    counts['admissible pairs on distinct retained axes'] += 1
                    check(not worst(sub(r,s)),H,x,y)
        # Test that the real cube bound applies to the common span.
        check(len(H)<=2**common_rank)
        worst.cache_clear()


def main():
    counts = Counter()
    for d in range(5):
        for split in range(d+1):
            test(d,split,counts)
    for name in sorted(counts):
        print(name,counts[name])


if __name__ == '__main__':
    main()
