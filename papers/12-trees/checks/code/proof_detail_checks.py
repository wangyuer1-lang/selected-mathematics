"""Exact checks for the referee-2 proof expansions; standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
import json
import independent_p3_checks as words
from direct_tree_extraction_checks import extract


def decode_signature(sig):
    n = sig[0]
    assert len(sig) == n
    children = []
    cursor = 1
    while cursor < n:
        length = sig[cursor]
        assert 1 <= length <= n - cursor
        children.append(decode_signature(sig[cursor:cursor + length]))
        cursor += length
    assert cursor == n
    return tuple(children)


def ghost_polynomial(parts, cuts):
    polynomial = {(0, 0, 0): 1}
    destinations = []
    for i, (removed, retained) in enumerate(cuts):
        assert removed in parts[i]
        j = next(j for j, part in enumerate(parts) if retained in part)
        assert j > i
        destinations.append(j + 1)
        result = defaultdict(int)
        for power, coefficient in polynomial.items():
            positive = list(power)
            negative = list(power)
            positive[j] += 1
            negative[i] += 1
            result[tuple(positive)] += coefficient
            result[tuple(negative)] -= coefficient
        polynomial = {p: c for p, c in result.items() if c}
    return destinations, polynomial


def specialize(polynomial):
    result = defaultdict(int)
    for (a, b, c), coefficient in polynomial.items():
        result[a + b, c] += coefficient
    return {p: c for p, c in result.items() if c}


@lru_cache(None)
def shuffle(a, b):
    if not a:
        return {b: 1}
    if not b:
        return {a: 1}
    result = Counter()
    for w, c in shuffle(a[1:], b).items():
        result[(a[0],) + w] += c
    for w, c in shuffle(a, b[1:]).items():
        result[(b[0],) + w] += c
    return dict(result)


# A scalar infinitesimal character with a nonzero antisymmetric length-two part.
f = {(0,): 2, (1,): 3, (0, 1): 5, (1, 0): -5}


@lru_cache(None)
def convolution_power(w, k):
    if k == 0:
        return int(not w)
    return sum(f.get(w[:i], 0) * convolution_power(w[i:], k - 1)
               for i in range(1, len(w) + 1))


@lru_cache(None)
def exponential(w):
    return sum((Fraction(convolution_power(w, k), factorial(k))
                for k in range(len(w) + 1)), Fraction(0))


def main():
    signature_count = 0
    matrix_count = 0
    for n in range(1, 8):
        trees = sorted(words.trees(n), key=words.signature)
        signatures = [words.signature(t) for t in trees]
        assert len(set(signatures)) == len(trees)
        for sig, t in zip(signatures, trees):
            assert decode_signature(sig) == t
            signature_count += 1
        for i, s in enumerate(trees):
            for j, t in enumerate(trees):
                coefficient = words.lie(t).get(words.word(s), 0)
                assert i >= j or coefficient == 0
                assert i != j or coefficient == 1
                matrix_count += 1

    edges = [(0, 1), (1, 2), (2, 3), (3, 4)]
    histories = list(words.histories(frozenset(range(5)), edges, 2))
    nonstar_parts = tuple(map(frozenset, [{0}, {1}, {2, 3, 4}]))
    selected = [(parts, cuts) for parts, cuts in histories if parts == nonstar_parts]
    assert len(selected) == 1
    destinations, nonstar = ghost_polynomial(*selected[0])
    assert destinations == [2, 3]
    assert nonstar == {(0, 1, 1): 1, (0, 2, 0): -1,
                       (1, 0, 1): -1, (1, 1, 0): 1}
    assert specialize(nonstar) == {}
    star_histories = [(parts, cuts) for parts, cuts in histories
                     if parts[-1] == frozenset({2})]
    assert len(star_histories) == 2
    combined = defaultdict(int)
    for parts, cuts in star_histories:
        j, polynomial = ghost_polynomial(parts, cuts)
        assert j == [3, 3]
        assert sorted(map(len, parts)) == [1, 2, 2]
        for powers, coefficient in specialize(polynomial).items():
            combined[powers] += coefficient
    normalized = {p: Fraction(c, factorial(2)) for p, c in combined.items()}
    assert normalized == {(0, 2): 1, (1, 1): -2, (2, 0): 1}
    law = words.graph_law(5, edges, [0] * 5)
    actual = extract(law, 5, 0)
    expected = Counter({
        (5, 0, 0, ()): 1,
        (4, 1, 0, (1,)): 2,
        (3, 1, 0, (2,)): 2, (3, 2, 0, (1, 1)): 1,
        (2, 1, 0, (3,)): 2, (2, 2, 0, (1, 2)): 2,
        (1, 1, 0, (4,)): 2, (1, 2, 0, (1, 3)): 2,
        (1, 2, 0, (2, 2)): 1,
    })
    assert actual == expected
    assert sum(actual.values()) == 15 and len(actual) == 9

    checked_pairs = 0
    for total in range(7):
        for left_n in range(total + 1):
            for letters in product(range(2), repeat=total):
                a, b = letters[:left_n], letters[left_n:]
                sh = shuffle(a, b)
                assert sum(c * f.get(w, 0) for w, c in sh.items()) == (
                    f.get(a, 0) * int(not b) + int(not a) * f.get(b, 0))
                assert sum(c * exponential(w) for w, c in sh.items()) == (
                    exponential(a) * exponential(b))
                checked_pairs += 1
    assert exponential(()) == 1
    assert exponential((0, 1)) == 8 and exponential((1, 0)) == -2
    report = {
        'all_passed': True,
        'signature_decodings': signature_count,
        'ordered_pairing_entries': matrix_count,
        'nonstar_destinations': destinations,
        'nonstar_ghost_terms': [{'powers': p, 'coefficient': c}
                              for p, c in sorted(nonstar.items())],
        'nonstar_specialization_zero': True,
        'star_orders': len(star_histories),
        'path_connected_sets': 15,
        'path_polynomial_terms': 9,
        'path_polynomial': [{'key': k, 'coefficient': c}
                           for k, c in sorted(actual.items())],
        'infinitesimal_and_exponential_pairs': checked_pairs,
        'scope': 'All plane rooted trees through order seven; exact two-cut '
                 'P5 histories and direct word-to-polynomial extraction; '
                 'a scalar infinitesimal character with a degree-two '
                 'commutator term on all binary word pairs of total length at most six.'
    }
    out = Path(__file__).resolve().parent / 'output/proof_detail_checks.json'
    out.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('PASS signature decoding:', signature_count,
          '; ordered pairing entries:', matrix_count)
    print('PASS P5 ghost cancellation, two orders, normalization, 15 intervals')
    print('PASS infinitesimal identity and convolution exponential:', checked_pairs)


if __name__ == '__main__':
    main()
