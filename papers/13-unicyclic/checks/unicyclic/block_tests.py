"""Tagged block tests for orders nine and ten. Run without -O.

See 08_TwoPaths, sections 3 and 4. One balanced Lie bracket and
relabelings suffice, except for a final small five-block calculation.
"""
from functools import cache
from itertools import combinations, permutations
import numpy as np
from linear import P, powers, mul, points, kernel, meet


@cache
def bracket(word, balanced=True):
    if len(word) == 1:
        return [(word, 1)]
    h = len(word)//2 if balanced else 1
    return [(u, c) for p, a in bracket(word[:h], balanced)
            for q, b in bracket(word[h:], balanced)
            for u, c in ((p+q, a*b), (q+p, -a*b))]


def vand(x):
    return mul(b-a for a, b in zip(x, x[1:]))


def delta(x):
    return mul(list(x) + [b-a for a, b in combinations(x, 2)])


def first_shape(x):
    return sum(delta((x[0], a, b, x[-1]))
               for a, b in zip(x[1:-2], x[2:-1])) % P


def quotient(x):
    """For four entries this is Delta/(a*d*V).
    For five entries this is the second shape divided by a*e*V.
    """
    if len(x) == 4:
        a, b, c, d = x
        return mul((b, c, c-a, d-a, d-b))
    a, b, c, d, e = x
    return mul((c-a, d-b, e-c, a+b-d-e))


def tests(y, x):
    a, b = x[0], x[-1]
    return np.concatenate([y, y*(a+b) % P, y*a*b % P])


def monomials(x, exps):
    return np.column_stack([mul(x[i] for i, e in enumerate(u)
                                for _ in range(e))*np.ones_like(x[0])
                            for u in exps])


def system(n, d, extend=False):
    """One column for each active order and monomial on the labels.
    The optional columns are the common parameters of pair mergers.
    """
    W = [(p, s) for p, s in bracket(tuple(range(n))) if p[0] < p[-1]]
    exps = powers(n, d+1-n)
    N = len(W)*len(exps)//2 + 32
    x = points(n, N)
    R = monomials(x, exps)
    cols = []
    pairs = list(combinations(range(n), 2))
    extra = np.zeros((3*N, len(pairs)), dtype=np.int64)
    for p, sign in W:
        z = x[list(p)]
        G = sign*mul([vand(z), z[0], z[-1]]) % P
        base = tests(G*vand(z) % P, z)
        cols.append(base[:, None]*np.tile(R, (3, 1)) % P)
        if extend:
            edges = np.diff(z, axis=0)
            for i in range(n-1):
                short = np.delete(z, i+1, axis=0)
                g = mul([G, quotient(short)]+
                        [a for j, a in enumerate(edges) if j != i])
                pair = tuple(sorted(p[i:i+2]))
                extra[:, pairs.index(pair)] += tests(g, z)
    if extend:
        cols.append(extra % P)
    return np.column_stack(cols), W, exps, x


def orientation_projection(K, orders, exps):
    """Every order of the tagged blocks can occupy any active position.
    Transfer monomials from label coordinates to position coordinates.
    """
    width = len(exps)
    H = np.eye(width, dtype=np.int64)
    index = {u: k for k, u in enumerate(exps)}
    for j, (p, _) in enumerate(orders):
        B = K[j*width:(j+1)*width]
        for v in (p, p[::-1]):
            idx = [index[tuple(u[i] for i in v)] for u in exps]
            H = meet(H, B[np.argsort(idx)])
    return H


def small_classes(n, local, exps):
    """Use the surviving position-coordinate columns, all right-nested
    brackets ending in label n-1, and 16 integer tuples at each.
    """
    x = points(n, 16)
    W = [p for p in permutations(range(n)) if p[0] < p[-1]]
    samples = []
    for p in W:
        z = x[list(p)]
        main = (monomials(z, exps) @ local) % P
        v = tests(mul((vand(z)**2, z[0], z[-1])), z)
        samples.append(v[:, None]*np.tile(main, (3, 1)) % P)
    rows = []
    for u in permutations(range(n-1)):
        coeff = dict(bracket(u+(n-1,), False))
        rows.append(np.column_stack([coeff.get(p, 0)*B
                                     for p, B in zip(W, samples)]))
    M = np.vstack(rows)
    K = kernel(M)
    assert K.shape[1] == 1
    # The identical scalar on all orders, multiplying the given
    # shape in position coordinates, is exactly the surviving line.
    y = points(n, len(exps)+17)
    R = monomials(y, exps)
    assert kernel(R).shape[1] == 0
    phi = quotient(y)
    H = kernel(np.column_stack((R @ local % P, -phi)))
    assert H.shape[1] == 1 and H[-1, 0] == 1
    v = np.tile(H[:-1, 0], len(W))
    assert not np.any(M @ v % P)
    return len(v)


def pair_test(n):
    M, W, exps, x = system(n, 8, True)
    K = kernel(M)
    pairs = list(combinations(range(n), 2))
    D = K[-len(pairs):]
    H = np.eye(len(pairs), dtype=np.int64)
    for step, v in enumerate(permutations(range(n)), 1):
        perm = [pairs.index(tuple(sorted((v[i], v[j])))) for i, j in pairs]
        H = meet(H, D[perm])
        if H.shape[1] == 1:
            break
    assert H.shape[1] == 1 and np.all(H == H[0, 0])
    print('merge', n, 'columns', M.shape[1], 'nullity', K.shape[1],
          'permutations', step, 'pair space = constants')


def shape_row(x, p, e):
    z = x[list(p)]
    return e*tests(mul((vand(z), first_shape(z))), z)


def execute():
    print('degree blocks active_columns local_nullity projected_dimension')
    for d in (7, 8):
        for n in range(2, d+2):
            M, W, exps, x = system(n, d)
            K = kernel(M)
            H = orientation_projection(K, W, exps)
            print(d, n, M.shape[1], K.shape[1], H.shape[1], flush=True)
            if d == 8 and n >= 4:
                assert not np.any(sum(shape_row(x, p, e) for p, e in W) % P)
            if d == 8 and n in (4, 5):
                count = small_classes(n, H, exps)
                print('  all orders reduced to', count, 'columns, nullity 1')
                if n == 5:
                    for u in permutations(range(n-1)):
                        Q = bracket(u+(n-1,), False)
                        assert not np.any(sum(shape_row(points(n, 16), p, e)
                                              for p, e in Q) % P)
            else:
                assert H.shape[1] == 0
    pair_test(5)
    pair_test(6)
    print('PASS')


if __name__ == '__main__':
    execute()
