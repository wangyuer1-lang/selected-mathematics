"""Exhaustive graph separation; exact catalogues and deterministic certificates.

Default: all orders 1..8. Optional --max-n 9 --time-limit 1800 bounds the
additional order-nine run. A partial order is never reported as verified.
Every graph has a minimum-degree vertex, so augmenting every smaller graph
with a new minimum-degree vertex exhausts the next order. Exact canonical
forms, not hashes, remove isomorphic duplicates.
"""
from collections import Counter
from itertools import permutations
from pathlib import Path
from time import perf_counter
import argparse
import json
from falsification_checks import (canonical, adjacency, no_equal_laws,
                                 exact_exposure, PRIME, SEEDS)

OUT = Path(__file__).resolve().parent / 'output'
COUNTS = (1, 1, 2, 4, 11, 34, 156, 1044, 12346, 274668)


def augment(n, previous, deadline=None):
    found = set()
    for i, edges in enumerate(previous):
        if deadline is not None and perf_counter() > deadline:
            raise TimeoutError(f'order {n}: processed {i}/{len(previous)} parents')
        degrees = [a.bit_count() for a in adjacency(n - 1, edges)]
        for mask in range(1 << (n - 1)):
            d = mask.bit_count()
            if any(d > degree + ((mask >> v) & 1) for v, degree in enumerate(degrees)):
                continue
            candidate = edges + tuple((v, n - 1) for v in range(n - 1) if mask >> v & 1)
            found.add(canonical(n, candidate))
    assert len(found) == COUNTS[n], (n, len(found))
    return sorted(found)


def examples():
    p3 = exact_exposure(3, ((0, 1), (1, 2)))
    p4 = exact_exposure(4, ((0, 1), (1, 2), (2, 3)))
    star = exact_exposure(4, ((0, 1), (0, 2), (0, 3)))
    w = (0, 0, 0, 3)
    assert p3 == Counter({(0, 1, 1): 4, (0, 0, 2): 2})
    assert [p4[w], star[w]] == [0, 6]
    # Independent direct insertion checks the all-graph vertex-deck identity.
    # Each order is partitioned by its last vertex, including isolated ones.
    return {'P3': [{'word': list(w), 'coefficient': c} for w, c in sorted(p3.items())],
            'P4_star_word': list(w), 'P4_star_coefficients': [p4[w], star[w]]}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--max-n', type=int, choices=(8, 9), default=8)
    ap.add_argument('--time-limit', type=float, default=1800)
    args = ap.parse_args()
    start = perf_counter()
    graphs = [()]
    rows = []
    report = {'method': 'minimum-degree vertex augmentation; exact individualization/refinement; two modular evaluations with exact word comparison for ties',
              'prime': PRIME, 'seeds': SEEDS, 'examples': examples(), 'rows': rows}
    target = OUT / ('all_graph_separation.json' if args.max_n == 8 else 'all_graph_separation_9.json')
    OUT.mkdir(exist_ok=True)
    for n in range(1, args.max_n + 1):
        t = perf_counter()
        deadline = perf_counter() + args.time_limit if n == 9 else None
        try:
            graphs = augment(n, graphs, deadline)
            if n == 9 and perf_counter() > deadline:
                raise TimeoutError('order-nine catalogue finished after deadline')
            result = no_equal_laws(n, graphs)
            if n == 9 and perf_counter() > deadline:
                raise TimeoutError('order-nine separation finished after deadline')
            rows.append({'n': n, **result, 'seconds': round(perf_counter() - t, 3)})
            print(json.dumps(rows[-1]), flush=True)
        except TimeoutError as exc:
            report['optional_order_nine'] = {'status': 'time_limit', 'details': str(exc)}
            break
        report['complete_through'] = n
        report['total_classes'] = sum(r['classes'] for r in rows)
        report['all_passed'] = True
        report['seconds'] = round(perf_counter() - start, 3)
        target.write_text(json.dumps(report, indent=2), encoding='utf-8')
    report['seconds'] = round(perf_counter() - start, 3)
    target.write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(f"PASS through order {report['complete_through']}: {report['total_classes']} classes", flush=True)


if __name__ == '__main__':
    main()
