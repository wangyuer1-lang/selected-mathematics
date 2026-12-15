"""Local independent checks for the U transcription, standard library only."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
import strictness_certificate as certificate
scope=vars(certificate)

def cut_law(n, edges, marks):
    neighbours = [set() for _ in range(n)]
    for a, b in edges:
        neighbours[a].add(b)
        neighbours[b].add(a)
    result = Counter()
    for order in permutations(range(n)):
        seen = set()
        word = []
        for vertex in order:
            word.append(len(neighbours[vertex] & seen))
            seen.add(vertex)
        last = max((order.index(v) for v in marks), default=-1) + 1
        for k in range(last, n + 1):
            result[tuple(word[:k]), tuple(word[k:])] += 1
    return result

edges = [(0, 1), (1, 2), (2, 3), (3, 4)]
laws = [cut_law(5, edges, marks) for marks in ({0, 1, 3}, {0, 2, 3})]
for left_length in (3, 5):
    layers = [Counter({key: value for key, value in law.items()
                       if len(key[0]) == left_length}) for law in laws]
    assert layers[0] == layers[1]
witness = ((0, 0, 0, 2), (2,))
assert [law[witness] for law in laws] == [0, 6]

def attachment_sizes(edges,cycle):
    adj=[set() for _ in range(12)];cadj={}
    for a,b in edges:
        if (a,b) in cycle:
            cadj.setdefault(a,set()).add(b);cadj.setdefault(b,set()).add(a)
        else:adj[a].add(b);adj[b].add(a)
    order=[min(cadj)];previous=None
    while True:
        choices=cadj[order[-1]]-{previous}
        nxt=min(choices)
        if nxt==order[0]:break
        previous=order[-1];order.append(nxt)
    sizes=[]
    for root in order:
        seen={root};stack=[root]
        while stack:
            v=stack.pop()
            for w in adj[v]-seen:seen.add(w);stack.append(w)
        sizes.append(len(seen))
    return sizes

sizes_g=attachment_sizes(scope['G'],scope['CG'])
sizes_h=attachment_sizes(scope['H'],scope['CH'])
assert sizes_g==[6,2,3,1] and sizes_h==[5,4,2,1]

# Direct graph-side U and cycle-deletion counting identity on the two witnesses.
# This checks (7.4)/(7.5) on the pair, not the word-side forest projection.
for uk, fk, graph in ((scope['ug'], scope['fg'], 'G'),
                      (scope['uh'], scope['fh'], 'H')):
    cyclic = Counter({part: count for (part, nullity), count in uk.items()
                      if nullity == 1})
    one_missing = Counter()
    forests = Counter()
    for (part, cycle_edges, bridges), count in fk.items():
        forests[part] += count
        if cycle_edges == 3:
            one_missing[part] += count
    assert one_missing == Counter({part: 4 * count
                                  for part, count in cyclic.items()})
    assert forests == Counter({part: count for (part, nullity), count
                               in uk.items() if nullity == 0})

report = {
    'ordered_attachment_sizes': {'G': sizes_g, 'H': sizes_h},
    'source_pdf_pages_visually_checked': list(range(3, 15)),
    'appendix_A': {'subsets_each': 4096, 'equal_U': True,
                   'common_nonzero_coefficients': len(scope['ug']),
                   'typed_witness_G': scope['fg'][(1, 2, 3, 6), 0, 8],
                   'typed_witness_H': scope['fh'][(1, 2, 3, 6), 0, 8]},
    'example_3_5': {'vertex_orders_per_marked_set': 120,
                    'extreme_layers_equal': [3, 5],
                    'middle_layer_witness': [0, 6]},
    'equations_7_4_7_5': 'verified graph-side on G and H by edge subsets',
    'not_checked_here': ['all source section 8 catalogue counts',
                         'word-side forest projection implementation',
                         'P1/P2/P3 imported proofs in full'],
}
(ROOT / 'output/unicyclic_examples.json').write_text(
    json.dumps(report, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
print(json.dumps(report, indent=2))
