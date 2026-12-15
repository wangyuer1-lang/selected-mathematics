"""Independent finite falsification checks requested in Claude R1, M5.

Standard library only; no imports from the earlier mathematical checkers.
Every catalogue is generated from scratch, with exact isomorphism reduction.
Distinct modular evaluations certify inequality, without probabilistic error.
Equal evaluations are resolved by full integer word counters, never accepted
as evidence of equality. The full U polynomial is checked by edge-set BFS.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
from time import perf_counter
import hashlib
import json
import math

OUT = Path(__file__).resolve().parent / 'output'
PRIME = 1000000007
SEEDS = ('exposure-R1-20260928-A', 'exposure-R1-20260928-B')
GRAPH_COUNTS = (1, 1, 2, 4, 11, 34, 156, 1044)
TREE_COUNTS = (0, 1, 1, 1, 2, 3, 6, 11, 23, 47, 106, 235, 551)


def adjacency(n, edges):
    adj = [0] * n
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    return adj


def canonical(n, edges, root=None):
    """Exact individualization/refinement; only twin automorphisms are pruned.

    Ordered cells refine by counts into every existing cell. Individualize
    every non-twin representative in a non-singleton cell. At a discrete leaf
    record the relabelled edge set (and distinguished root when supplied).
    Taking the minimum is an exact canonical form, not a WL hash.
    """
    adj = adjacency(n, edges)
    cells = defaultdict(list)
    for v in range(n):
        cells[(v == root, adj[v].bit_count())].append(v)

    def visit(part):
        while True:
            masks = [sum(1 << v for v in cell) for cell in part]
            refined = []
            for cell in part:
                groups = defaultdict(list)
                for v in cell:
                    groups[tuple((adj[v] & mask).bit_count() for mask in masks)].append(v)
                refined.extend(groups[k] for k in sorted(groups))
            if len(refined) == len(part):
                break
            part = refined
        if len(part) == n:
            order = [cell[0] for cell in part]
            inv = {v: i for i, v in enumerate(order)}
            result = tuple(sorted(tuple(sorted((inv[a], inv[b]))) for a, b in edges))
            return result if root is None else (result, inv[root])
        j = min((i for i, cell in enumerate(part) if len(cell) > 1), key=lambda i: len(part[i]))
        cell = part[j]
        representatives = []
        best = None
        for v in cell:
            if any((adj[v] & ~(1 << w)) == (adj[w] & ~(1 << v)) for w in representatives):
                continue
            representatives.append(v)
            candidate = visit(part[:j] + [[v], [w for w in cell if w != v]] + part[j + 1:])
            if best is None or candidate < best:
                best = candidate
        return best

    return visit([cells[k] for k in sorted(cells)])


def components(n, edges):
    adj = adjacency(n, edges)
    unseen = (1 << n) - 1
    result = []
    while unseen:
        first = unseen & -unseen
        unseen ^= first
        found = first
        todo = first
        while todo:
            bit = todo & -todo
            todo ^= bit
            new = adj[bit.bit_length() - 1] & unseen
            unseen ^= new
            found |= new
            todo |= new
        result.append(tuple(v for v in range(n) if found >> v & 1))
    return result


def induced(edges, vertices):
    inv = {v: i for i, v in enumerate(vertices)}
    return tuple(sorted(tuple(sorted((inv[a], inv[b]))) for a, b in edges if a in inv and b in inv))


def tree_code(n, edges):
    adj = adjacency(n, edges)
    def rooted(v, parent):
        return tuple(sorted(rooted(w, v) for w in range(n) if adj[v] >> w & 1 and w != parent))
    return min(rooted(v, -1) for v in range(n))


def tree_from_code(code):
    edges = []
    size = 0
    def add(node, parent):
        nonlocal size
        v = size
        size += 1
        if parent is not None:
            edges.append((parent, v))
        for child in node:
            add(child, v)
    add(code, None)
    return tuple(edges)


def trees_through(max_n):
    trees = {1: [()]}
    for n in range(2, max_n + 1):
        codes = {tree_code(n, e + ((v, n - 1),)) for e in trees[n - 1] for v in range(n - 1)}
        trees[n] = [tree_from_code(c) for c in sorted(codes)]
        assert len(trees[n]) == TREE_COUNTS[n], (n, len(trees[n]))
    return trees


def graphs_through_seven():
    graphs = {0: [()]}
    for n in range(1, 8):
        graphs[n] = sorted({canonical(n, e + tuple((v, n - 1) for v in range(n - 1) if mask >> v & 1))
                            for e in graphs[n - 1] for mask in range(1 << (n - 1))})
        assert len(graphs[n]) == GRAPH_COUNTS[n], (n, len(graphs[n]))
    return graphs


def graphs_eight_edges_eight(seven):
    # Deleting vertex 7 leaves an arbitrary seven-vertex graph with 1..8 edges.
    result = set()
    for e in seven:
        degree = 8 - len(e)
        if 0 <= degree <= 7:
            for near in combinations(range(7), degree):
                result.add(canonical(8, e + tuple((v, 7) for v in near)))
    return sorted(result)


def exact_exposure(n, edges, root=None):
    """Literal permutations, independent of the subset evaluation recurrence."""
    adj = adjacency(n, edges)
    result = Counter()
    for order in permutations(range(n)):
        seen = 0
        word = []
        for v in order:
            word.append((adj[v] & seen).bit_count())
            seen |= 1 << v
        w = tuple(word)
        if root is None:
            result[w] += 1
        else:
            for k in range(order.index(root) + 1, n + 1):
                result[(w[:k], w[k:])] += 1
    return result


@lru_cache(None)
def point(n, seed, alphabet='x'):
    return tuple(tuple(1 + int.from_bytes(hashlib.sha256(f'{seed}/{alphabet}/{n}/{i}/{a}'.encode()).digest()[:8], 'big') % (PRIME - 1)
                       for a in range(n)) for i in range(n + 1))


def exposure_evaluation(n, edges, seed):
    adj = adjacency(n, edges)
    x = point(n, seed)
    dp = [0] * (1 << n)
    dp[0] = 1
    for mask in range(1, 1 << n):
        i = mask.bit_count() - 1
        total = 0
        rest = mask
        while rest:
            bit = rest & -rest
            rest ^= bit
            v = bit.bit_length() - 1
            previous = mask ^ bit
            total += dp[previous] * x[i][(adj[v] & previous).bit_count()]
        dp[mask] = total % PRIME
    return dp[-1]


def cut_evaluation(n, edges, root, seed):
    adj = adjacency(n, edges)
    x, y, z = point(n, seed), point(n, seed, 'y'), point(n, seed, 'z')
    answer = 0
    for k in range(1, n + 1):
        dp = [0] * (1 << n)
        dp[0] = 1
        for mask in range(1, 1 << n):
            i = mask.bit_count() - 1
            row = x[i] if i < k else y[i - k]
            total = 0
            rest = mask
            while rest:
                bit = rest & -rest
                rest ^= bit
                v = bit.bit_length() - 1
                if i >= k and v == root:
                    continue
                previous = mask ^ bit
                total += dp[previous] * row[(adj[v] & previous).bit_count()]
            dp[mask] = total % PRIME
        answer += z[k][0] * dp[-1]
    return answer % PRIME


def evaluate_counter(law, n, seed, cuts=False):
    x, y, z = point(n, seed), point(n, seed, 'y'), point(n, seed, 'z')
    value = 0
    for w, c in law.items():
        left, right = w if cuts else (w, ())
        term = c
        for i, a in enumerate(left):
            term = term * x[i][a] % PRIME
        for i, a in enumerate(right):
            term = term * y[i][a] % PRIME
        if cuts:
            term = term * z[len(left)][0] % PRIME
        value += term
    return value % PRIME


def fingerprints(n, edges, root=None):
    return tuple(exposure_evaluation(n, edges, s) if root is None else cut_evaluation(n, edges, root, s) for s in SEEDS)


def no_equal_laws(n, objects, rooted=False):
    buckets = defaultdict(list)
    exact_ties = 0
    for item in objects:
        edges, root = item if rooted else (item, None)
        fp = fingerprints(n, edges, root)
        for old in buckets[fp]:
            old_e, old_r = old if rooted else (old, None)
            exact_ties += 1
            assert exact_exposure(n, edges, root) != exact_exposure(n, old_e, old_r), ('COLLISION', n, item, old)
        buckets[fp].append(item)
    digest = hashlib.sha256(repr(sorted((fp, b) for fp, b in buckets.items())).encode()).hexdigest()
    return {'classes': len(objects), 'distinct_evaluation_vectors': len(buckets), 'exact_tie_resolutions': exact_ties, 'fingerprint_sha256': digest}


@lru_cache(None)
def shuffle_words(a, b):
    if not a:
        return Counter({b: 1})
    if not b:
        return Counter({a: 1})
    result = Counter()
    for w, c in shuffle_words(a[1:], b).items():
        result[(a[0],) + w] += c
    for w, c in shuffle_words(a, b[1:]).items():
        result[(b[0],) + w] += c
    return result


def shuffle_laws(a, b):
    result = Counter()
    for wa, ca in a.items():
        for wb, cb in b.items():
            for w, c in shuffle_words(wa, wb).items():
                result[w] += ca * cb * c
    return result


def lower(law):
    result = Counter()
    for w, c in law.items():
        for i, a in enumerate(w):
            if a:
                result[w[:i] + (a - 1,) + w[i + 1:]] += c * a
    return result


def left_lie(word):
    result = {word[:1]: 1}
    for a in word[1:]:
        updated = defaultdict(int)
        for w, c in result.items():
            updated[w + (a,)] += c
            updated[(a,) + w] -= c
        result = {w: c for w, c in updated.items() if c}
    return result


def is_cograph(n, edges):
    # Forbidden induced P4 criterion, without using the reconstruction proof.
    for four in combinations(range(n), 4):
        e = induced(edges, four)
        if len(e) == 3 and sorted(x.bit_count() for x in adjacency(4, e)) == [1, 1, 2, 2]:
            return False
    return True


def cycle_length(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    leaves = [v for v in range(n) if len(adj[v]) == 1]
    removed = set()
    while leaves:
        v = leaves.pop()
        removed.add(v)
        for w in tuple(adj[v]):
            adj[w].remove(v)
            if len(adj[w]) == 1:
                leaves.append(w)
        adj[v].clear()
    return n - len(removed)


def full_U_bfs(n, edges):
    out = Counter()
    for mask in range(1 << len(edges)):
        retained = tuple(e for j, e in enumerate(edges) if mask >> j & 1)
        sizes = tuple(sorted(map(len, components(n, retained))))
        out[(sizes, len(retained) - n + len(sizes))] += 1
    return out


def main():
    start = perf_counter()
    OUT.mkdir(exist_ok=True)
    graphs = graphs_through_seven()
    trees = trees_through(12)
    comparison = {n: [e for e in graphs[n] if len(e) == n] for n in range(3, 8)}
    comparison[8] = graphs_eight_edges_eight(graphs[7])
    uni = {n: [e for e in comparison[n] if len(components(n, e)) == 1] for n in comparison}
    assert [len(uni[n]) for n in range(3, 9)] == [1, 2, 5, 13, 33, 89]
    # Check modular DP against literal permutations and canonicalization against
    # brute-force relabelling on every <=5-vertex graph and each root.
    calibration = 0
    for n in range(1, 6):
        for e in graphs[n]:
            law = exact_exposure(n, e)
            assert sum(law.values()) == math.factorial(n)
            assert all(exposure_evaluation(n, e, s) == evaluate_counter(law, n, s) for s in SEEDS)
            assert len({canonical(n, tuple((p[a], p[b]) for a, b in e)) for p in permutations(range(n))}) == 1
            for root in range(n):
                klaw = exact_exposure(n, e, root)
                assert sum(klaw.values()) == math.factorial(n) * (n + 1) // 2
                assert all(cut_evaluation(n, e, root, s) == evaluate_counter(klaw, n, s, True) for s in SEEDS)
                calibration += 1
    print('PASS independent recurrence/canonicalization calibration', calibration, flush=True)
    A = []
    for n in range(1, 13):
        row = {'n': n, **no_equal_laws(n, trees[n])}
        A.append(row)
        print('A', row, flush=True)
    B = {'trees': [], 'unicyclic': []}
    for name, catalogue in [('trees', {n: trees[n] for n in range(1, 9)}), ('unicyclic', uni)]:
        for n, free in catalogue.items():
            rooted = sorted({canonical(n, e, r) for e in free for r in range(n)})
            row = {'n': n, **no_equal_laws(n, rooted, True)}
            B[name].append(row)
            print('B', name, row, flush=True)
    C = []
    for n, all_graphs in comparison.items():
        groups = defaultdict(list)
        for e in all_graphs:
            groups[fingerprints(n, e)].append(e)
        candidates = set(uni[n])
        eligible = set()
        for e in candidates:
            degrees = [a.bit_count() for a in adjacency(n, e)]
            if cycle_length(n, e) == 3 or degrees.count(max(degrees)) == 1:
                eligible.add(e)
        genuine_collisions = []
        for bucket in groups.values():
            if len(bucket) > 1:
                for e, f in combinations(bucket, 2):
                    if exact_exposure(n, e) == exact_exposure(n, f):
                        assert e not in eligible and f not in eligible, ('Theorem C collision', n, e, f)
                        if e in candidates or f in candidates:
                            genuine_collisions.append([e, f])
        row = {'n': n, 'all_graphs_same_n_m': len(all_graphs), 'connected_unicyclic': len(candidates),
               'eligible': len(eligible), 'outside_hypothesis': len(candidates - eligible),
               'eligible_collisions': 0, 'boundary_collisions': genuine_collisions,
               'distinct_evaluation_vectors': len(groups)}
        C.append(row)
        print('C', row, flush=True)
    D = []
    witnesses = []
    sharpness = []
    for n in range(1, 8):
        cographs, derivatives = {}, {}
        connected_count = reducible_count = derivative_count = 0
        low_derivatives = defaultdict(list)
        for e in graphs[n]:
            law = exact_exposure(n, e)
            assert sum(law.values()) == math.factorial(n)
            parts = components(n, e)
            if len(parts) == 1:
                word = next(w for w in law if w.count(0) == 1)
                pairing = sum(c * law.get(w, 0) for w, c in left_lie(word).items())
                assert pairing == law[word] > 0
                connected_count += 1
                witnesses.append({'n': n, 'edges': e, 'lie_letters': word, 'pairing': pairing})
            else:
                product = Counter({(): 1})
                for vertices in parts:
                    product = shuffle_laws(product, exact_exposure(len(vertices), induced(e, vertices)))
                assert product == law
                reducible_count += 1
            key = tuple(sorted(law.items()))
            if is_cograph(n, e):
                assert key not in cographs
                cographs[key] = e
            derivative = tuple(sorted(lower(law).items()))
            if len(e) >= 4:
                if derivative in derivatives:
                    assert derivatives[derivative] == key, ('antiderivative collision', n, e)
                derivatives[derivative] = key
                derivative_count += 1
            elif len(e) == 3:
                for old_e, old_key in low_derivatives[derivative]:
                    if old_key != key:
                        sharpness.append({'n': n, 'G': old_e, 'H': e})
                low_derivatives[derivative].append((e, key))
        row = {'n': n, 'graphs': len(graphs[n]), 'connected_Lie_certificates': connected_count,
               'disconnected_shuffle_factorizations': reducible_count, 'cographs_distinguished': len(cographs),
               'graphs_at_least_four_edges': derivative_count, 'distinct_derivatives': len(derivatives)}
        D.append(row)
        print('D', row, flush=True)
    assert any(w['n'] == 4 for w in sharpness)
    # Same edge sets as the published certificate, but no imported code: BFS
    # instead of union-find for U, and direct exposure evaluation for E.
    G = ((0,1),(1,2),(2,3),(1,4),(0,5),(0,6),(6,7),(6,8),(8,9),(9,10),(0,11),(8,11))
    H = ((0,1),(1,2),(2,3),(1,4),(0,5),(5,6),(6,7),(5,8),(5,9),(9,10),(0,11),(9,11))
    ug, uh = full_U_bfs(12, G), full_U_bfs(12, H)
    assert ug == uh and len(ug) == 115 and sum(ug.values()) == 4096
    eg, eh = fingerprints(12, G), fingerprints(12, H)
    assert eg != eh
    E = {'n': 12, 'edge_subsets_each': 4096, 'common_U_terms': len(ug), 'U_equal': True,
         'E_G_evaluations': eg, 'E_H_evaluations': eh, 'E_distinct': True, 'G': G, 'H': H}
    print('E', E, flush=True)
    result = {'all_passed': True, 'seconds': round(perf_counter() - start, 3), 'prime': PRIME, 'seeds': SEEDS,
              'method': 'Exhaustive isomorphism catalogues; deterministic modular separation, with exact integer fallback for ties.',
              'calibration_rooted_inputs': calibration, 'A': A, 'B': B, 'C': C, 'D': D, 'E': E,
              'three_edge_sharpness_pairs': sharpness}
    (OUT / 'falsification_checks.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    (OUT / 'irreducibility_witnesses.json').write_text(json.dumps(witnesses, indent=2), encoding='utf-8')
    print('PASS R1 falsification checks', result['seconds'], 'seconds', flush=True)


if __name__ == '__main__':
    main()
