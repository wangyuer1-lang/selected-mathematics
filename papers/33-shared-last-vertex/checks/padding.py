"""Compare exact conditional count tables against the two padding operations."""
from collections import Counter
from itertools import combinations, permutations
from math import factorial


def counts(n, edges):
    adj = [set() for _ in range(n)]
    for x, y in edges:
        adj[x].add(y)
        adj[y].add(x)
    ans = [Counter() for _ in adj]
    for p in permutations(range(n)):
        w = tuple(sum(u in adj[v] for u in p[:i]) for i, v in enumerate(p))
        ans[p[-1]][w] += 1
    return ans


def complement(w):
    return tuple(i - a for i, a in enumerate(w))


def shuffle(hist, t, old, join):
    out = Counter()
    for w, mass in hist.items():
        if join:
            w = complement(w)
        prefix, last = (w[:-1], w[-1]) if old else (w, 0)
        nadd = t if old else t - 1
        for S in combinations(range(len(prefix) + nadd), nadd):
            u = iter(prefix)
            pref = tuple(0 if i in S else next(u) for i in range(len(prefix) + nadd))
            word = pref + (last,)
            out[complement(word) if join else word] += mass * factorial(nadd)
    return out


tested = 0
for n in range(1, 5):
    universe = list(combinations(range(n), 2))
    for mask in range(2 ** len(universe)):
        E = {e for i, e in enumerate(universe) if mask >> i & 1}
        pre = counts(n, E)
        total = sum(pre, Counter())
        for t in (1, 2):
            more = {e for e in combinations(range(n+t), 2) if e[1] >= n}
            for join in (False, True):
                direct = counts(n+t, E | more if join else E)
                predicted = [shuffle(c, t, True, join) for c in pre]
                predicted += [shuffle(total, t, False, join)] * t
                assert predicted == direct
                assert all(sum(c.values()) == factorial(n+t-1) for c in direct)
                tested += len(direct)
print("Verified isolate and clique-join updates for", tested, "conditional count tables.")
