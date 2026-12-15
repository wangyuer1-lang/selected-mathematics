"""Generate all unlabelled unicyclic graphs through the requested order.
The two integer evaluations are filters. Non-equality is conclusive; every
surviving collision must be checked exactly before being reported as such.
"""

from collections import Counter, defaultdict

import networkx as nx
from math import prod


def times(A, B):
    a, b, c, d = A
    x, y, z, w = B
    return a * x + b * z, a * y + b * w, c * x + d * z, c * y + d * w


def scan(N=12, exact_weight=False):
    roots = []
    lengths = []
    matrices = []
    codes = []
    if exact_weight:
        h, z = 17, 29
        f, g, k = 11, 3, 7
    else:
        h, z = 17, 1
        f, g, k = 11, 1, 1

    def add(total, left, small, u, v, w):
        if left == 0:
            roots.append(total)
            lengths.append(2 * total)
            matrices.append((u * f, u * g, v * g, v * k))
            codes.append(w << 1)
            return
        j = small
        while j < len(roots) and roots[j] <= left:
            a, b, c, d = matrices[j]
            add(
                total,
                left - roots[j],
                j,
                u * (a + c),
                v * (b + d),
                (w << lengths[j]) | codes[j],
            )
            j += 1

    for sz in range(1, N - 1):
        add(sz, sz - 1, 0, h, z, 1)

    codes_by_n = defaultdict(list)
    counts = Counter()
    collisions = defaultdict(list)
    for length in range(3, N + 1):
        word = [0] * length
        seen = {}

        def search(pos, p, remaining, M, code):
            if pos == length:
                if length % p:
                    return
                for j in range(p):
                    if word[j] != word[0]:
                        continue
                    for i in range(1, p):
                        if word[(j - i) % p] > word[i]:
                            return
                        if word[(j - i) % p] < word[i]:
                            break
                n = N - remaining
                counts[n] += 1
                codes_by_n[n].append(code)
                key = (n, M[0] + M[3])
                match = seen.setdefault(key, code)
                if match != code:
                    collisions[n].append((length, match, code))
                return
            t = word[pos - p] if pos else len(roots) - 1
            lim = remaining + pos - length + 1
            j = 0
            while j <= t and roots[j] <= lim:
                word[pos] = j
                search(
                    pos + 1,
                    p if j == t and pos else pos + 1,
                    remaining - roots[j],
                    times(M, matrices[j]),
                    (code << lengths[j]) | codes[j],
                )
                j += 1

        search(0, 0, N, (1, 0, 0, 1), 0)

    return counts, collisions, codes_by_n


def decode(c):
    s = bin(c)[2:]
    stack = []
    forests = []
    for i in s:
        if i == "1":
            stack.append([])
        else:
            sub = tuple(stack.pop())
            if stack:
                stack[-1].append(sub)
            else:
                forests.append(sub)
    assert not stack
    return tuple(forests)


def edges(c):
    adj = []

    def unpack(t):
        v = len(adj)
        adj.append(0)
        for a in t:
            u = unpack(a)
            adj[v] |= 1 << u
            adj[u] |= 1 << v
        return v

    cycle = [unpack(t) for t in decode(c)]
    for i, j in zip(cycle, cycle[1:] + cycle[:1]):
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return adj


def mul(A, B):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*B)) for row in A)


def diagonal(v):
    return tuple(tuple(x if i == j else 0 for j in range(len(v))) for i, x in enumerate(v))


def tr(M):
    return sum(M[i][i] for i in range(len(M)))


def palette(code, x=(1, 0, 1)):
    K = tuple(tuple(x[max(i, j)] for j in range(len(x))) for i in range(len(x)))

    def F(t):
        return tuple(prod(sum(val * b for val, b in zip(row, F(ch))) for ch in t) for row in K)

    M = diagonal((1,) * len(K))
    for t in decode(code):
        M = mul(M, mul(diagonal(F(t)), K))
    return tr(M)


from itertools import combinations, product
from collections import defaultdict, Counter


def shiftcanon(c):
    return min(v[j:] + v[:j] for v in (c, c[::-1]) for j in range(len(c)))


def sun(n, f=11, g=3, k=7, h=17, z=29):
    result = {}
    for size in range(3, n + 1):
        if n - size > size:
            continue
        for s in combinations(range(size), n - size):
            code = "".join("b" if i in s else "a" for i in range(size))
            if shiftcanon(code) != code:
                continue
            A = (h * f, h * g, z * g, z * k)
            R, V = h * f + z * g, h * g + z * k
            B = (R * h * f, R * h * g, V * z * g, V * z * k)
            M = (1, 0, 0, 1)
            for c in code:
                M = times(M, A if c == "a" else B)
            result[code] = (size, M[0] + M[3])
    bins = defaultdict(list)
    for a, b in result.items():
        bins[b].append(a)
    return len(bins), [L for L in bins.values() if len(L) > 1]


def independent(n):
    # Independent generation by adding a nonedge to each free tree.
    codes = set()
    for T in nx.nonisomorphic_trees(n):
        for a, b in nx.non_edges(T):
            cycle = nx.shortest_path(T, a, b)
            S = set(cycle)

            def branch(v, parent):
                return (
                    "("
                    + "".join(sorted(branch(j, v) for j in T[v] if j not in S and j != parent))
                    + ")"
                )

            codes.add(shiftcanon(tuple(branch(j, None) for j in cycle)))
    return codes


def canonical(t):
    def sub(a):
        return "(" + "".join(sorted(sub(b) for b in a)) + ")"

    return shiftcanon(tuple(sub(a) for a in t))


def all_codes(n):
    # Recursive specification of a rooted tree multiset and an ordered list.
    types = [None, [()]]

    def fill(size, first=1, offset=0):
        if size == 0:
            yield ()
        for s in range(first, size + 1):
            for j in range(offset if s == first else 0, len(types[s])):
                for rest in fill(size - s, s, j):
                    yield (types[s][j],) + rest

    for k in range(2, n - 1):
        types.append(list(fill(k - 1)))

    def necklaces(rem, cap, word):
        if rem == 0:
            if len(word) >= 3:
                yield canonical(word)
            return
        for k in range(1, min(rem, cap) + 1):
            for t in types[k]:
                yield from necklaces(rem - k, cap, word + (t,))

    return set(necklaces(n, n - 2, ()))


def full(c):
    # Gray-code all vertex subsets. b counts internal edges, d counts the cut.
    adj = edges(c)
    n = len(adj)
    a = b = d = s = 0
    prefix = Counter()
    general = Counter()
    for i in range(1 << n):
        if i:
            toggle = i & -i
            j = toggle.bit_length() - 1
            v = 1 if not s & toggle else -1
            t = (adj[j] & s).bit_count()
            a += v
            b += v * t
            d += v * (adj[j].bit_count() - 2 * t)
            s ^= toggle
        prefix[a, b] += 1
        general[a, b, d] += 1
    return prefix, general


def through12():
    # Get representatives from the weighted necklace generator.
    ca, pa, all1 = scan(12)
    cb, pb, all2 = scan(12, True)
    assert ca == cb and all1 == all2
    key_results = []
    for n in range(3, 13):
        first = {canonical(decode(code)) for code in all1[n]}
        other = independent(n)
        assert first == other == all_codes(n) and len(first) == ca[n]
        buckets = [defaultdict(list), defaultdict(list)]
        if n <= 12:
            for code in all1[n]:
                for j, row in enumerate(full(code)):
                    table = tuple(sorted(row.items()))
                    buckets[j][table].append(code)
            for j, out in enumerate((pa, pb)):
                pairs = {tuple(sorted(L)) for L in buckets[j].values() if len(L) > 1}
                assert all(len(L) == 2 for L in pairs)
                assert pairs == {tuple(sorted((x, y))) for _, x, y in out[n]}
        print(n, ca[n], len(pa[n]), len(pb[n]))
        for _, x, y in pa[n] if n == 9 else pb[n] if n == 12 else []:
            assert palette(x) != palette(y)
            print("Pair", x, y, "three intervals", palette(x), palette(y))
            key_results.append((x, y))
    return key_results


def trace_terms(word):
    out = Counter()
    for seq in product((0, 1), repeat=6):
        vertex = ["ab" if t == "A" else "cd" if t == "B" else "ef" for t in word]
        letters = [k[m] for k, m in zip(vertex, seq)]
        letters += ["xyz"[i + j] for i, j in zip(seq, seq[1:] + seq[:1])]
        out["".join(sorted(letters))] += 1
    return out


def check_six():
    lhs = trace_terms("ABCBAC")
    lhs.subtract(trace_terms("ABCACB"))
    rhs = Counter()
    for a, b, c, d in product(
        [("af", 1), ("be", -1)],
        [("xz", 1), ("yy", -1)],
        [("xz", 1), ("yy", -1)],
        [("adde", 1), ("bccf", -1)],
    ):
        rhs["".join(sorted("yy" + a[0] + b[0] + c[0] + d[0]))] += a[1] * b[1] * c[1] * d[1]
    assert not +(lhs - rhs) and not +(rhs - lhs)
    print("Six-letter identity checked by all 64 colourings per word")


if __name__ == "__main__":
    check_six()
    assert through12() == [
        (238410, 223410),
        (15480370, 14355682),
        (13839570, 13839660),
        (15775946, 15780746),
    ]
    for n in range(3, 19):
        na, a = sun(n)
        nb, b = sun(n, g=1, k=1, z=1)
        target = [] if n < 18 else [["aababbabaabb", "aababbaabbab"]]
        assert a == b == target
        print("Binary cycle", n, na + sum(len(g) - 1 for g in a), len(a))
    print("PASS: all small unicyclic classes, exact coefficients and binary cycle filters")
