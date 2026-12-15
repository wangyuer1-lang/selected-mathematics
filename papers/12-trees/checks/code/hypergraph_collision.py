"""Exact, standard-library certificate for a five-vertex hypergraph collision.

The proposed pair occurs in the supplied research package, in
15_INCIDENCE_DUALITY_HYPERGRAPH_2026-08-21/proofs/
minimal_uniform_collision_proof.md.  This implementation independently checks
both equality of enumerators and non-isomorphism; unequal edge sets alone do
not suffice for the latter.

Run: python review/hypergraph_collision.py
"""
from collections import Counter
from itertools import permutations
from pathlib import Path
import json
import math

N = 5
H0 = ((0, 1, 2), (0, 1, 4), (0, 3, 4), (2, 3, 4))
H1 = ((0, 1, 2), (0, 3, 4), (1, 3, 4), (2, 3, 4))


def normalize(edges):
    return tuple(sorted(tuple(sorted(e)) for e in edges))


def completion_word(order, edges):
    """Count each edge when its final endpoint is exposed."""
    positions = {v: i for i, v in enumerate(order)}
    word = [0] * len(order)
    for edge in edges:
        word[max(positions[v] for v in edge)] += 1
    return tuple(word)


def coverage_word(order, edges):
    """Independent prefix-set implementation of coverage-rank increments."""
    seen, ranks = set(), [0]
    for v in order:
        seen.add(v)
        ranks.append(sum(bool(seen.intersection(e)) for e in edges))
    return tuple(b - a for a, b in zip(ranks, ranks[1:]))


def image(edges, permutation):
    return normalize(tuple(permutation[v] for v in e) for e in edges)


def components(n, pairs):
    adjacency = [set() for _ in range(n)]
    for u, v in pairs:
        adjacency[u].add(v)
        adjacency[v].add(u)
    unseen, result = set(range(n)), []
    while unseen:
        todo, reached = [min(unseen)], set()
        while todo:
            v = todo.pop()
            if v in reached:
                continue
            reached.add(v)
            todo.extend(adjacency[v] - reached)
        unseen -= reached
        result.append(sorted(reached))
    return sorted(result)


def verify():
    vertex_set = set(range(N))
    assert all(len(e) == 3 and set(e) <= vertex_set for e in H0 + H1)
    assert len(set(H0)) == len(H0) and len(set(H1)) == len(H1)
    orders = list(permutations(range(N)))
    e0, e1, g0, g1 = Counter(), Counter(), Counter(), Counter()
    relabelings0, relabelings1, permutation_records = [], [], []
    isomorphisms = []
    for p in orders:
        w0, w1 = completion_word(p, H0), completion_word(p, H1)
        c0, c1 = coverage_word(tuple(reversed(p)), H0), coverage_word(tuple(reversed(p)), H1)
        assert w0 == tuple(reversed(c0))
        assert w1 == tuple(reversed(c1))
        e0[w0] += 1
        e1[w1] += 1
        g0[c0] += 1
        g1[c1] += 1
        r0, r1 = image(H0, p), image(H1, p)
        relabelings0.append(r0)
        relabelings1.append(r1)
        iso = r0 == normalize(H1)
        if iso:
            isomorphisms.append(p)
        permutation_records.append({
            'permutation': p, 'completion_word_H0': w0,
            'completion_word_H1': w1,
            'coverage_word_reversed_order_H0': c0,
            'coverage_word_reversed_order_H1': c1,
            'relabelled_H0': r0,
            'relabelled_H1': r1,
            'maps_H0_to_H1': iso,
        })
    canonical0, canonical1 = min(relabelings0), min(relabelings1)
    assert sum(e0.values()) == sum(e1.values()) == math.factorial(N)
    assert e0 == e1 and g0 == g1
    assert not isomorphisms and canonical0 != canonical1
    complements0 = normalize(vertex_set - set(e) for e in H0)
    complements1 = normalize(vertex_set - set(e) for e in H1)
    comp0, comp1 = components(N, complements0), components(N, complements1)
    assert len(comp0) == 1 and len(comp1) == 2
    assert sorted(map(len, comp1)) == [2, 3]
    expected = Counter({(0, 0, 0, 1, 3): 36, (0, 0, 0, 2, 2): 36,
                        (0, 0, 1, 0, 3): 12, (0, 0, 1, 1, 2): 36})
    assert e0 == expected
    result = {
        'n': N, 'uniformity': 3, 'edges_H0': H0, 'edges_H1': H1,
        'degree_multiset_H0': sorted(sum(v in e for e in H0) for v in range(N)),
        'degree_multiset_H1': sorted(sum(v in e for e in H1) for v in range(N)),
        'permutations_checked': len(orders),
        'completion_enumerator_equal': e0 == e1,
        'coverage_enumerator_equal': g0 == g1,
        'reversal_identity_checked_for_every_order': True,
        'enumerator': [{'word': w, 'H0_coefficient': e0[w],
                        'H1_coefficient': e1[w]} for w in sorted(e0)],
        'canonical_H0': canonical0, 'canonical_H1': canonical1,
        'canonical_codes_different': canonical0 != canonical1,
        'number_of_isomorphisms': len(isomorphisms),
        'complement_pairs_H0': complements0, 'complement_pairs_H1': complements1,
        'complement_graph_components_H0': comp0,
        'complement_graph_components_H1': comp1,
        'all_permutation_records': permutation_records,
    }
    path = (Path(__file__).resolve().parent/'output'/Path(__file__).with_suffix('.json').name)
    path.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print('PASS: two simple 3-uniform hypergraphs on 5 vertices, 4 edges each.')
    print('PASS: all 120 orders checked by edge completion and coverage prefixes.')
    print('PASS: identical 4-term enumerators, total coefficient 120.')
    print('PASS: all 120 relabelings tested, 0 isomorphisms, different canonical codes.')
    print('PASS: complement-pair graphs have component sizes [5] and [2, 3].')
    print('E = 36[0,0,0,1,3] + 36[0,0,0,2,2]'
          ' + 12[0,0,1,0,3] + 36[0,0,1,1,2]')
    return result


if __name__ == '__main__':
    verify()
