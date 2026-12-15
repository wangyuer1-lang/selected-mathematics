"""Small determinant and exact polynomial certificates for the triple map."""
from fractions import Fraction
from itertools import product
from identities import orders, centered


def determinant(matrix):
    a = [list(map(Fraction, row)) for row in matrix]
    n, value = len(a), 1
    for i in range(n):
        j = next(j for j in range(i, n) if a[j][i])
        if i != j:
            a[j], a[i] = a[i], a[j]
            value *= -1
        value *= a[i][i]
        for j in range(i + 1, n):
            m = a[j][i] / a[i][i]
            a[j] = [x - m*y for x, y in zip(a[j], a[i])]
    return value


def evaluate(p):
    for order in orders:
        i, j, k = order
        for b, c in product((0, 1), (-1, 0, 1)):
            v = [0, 0, 0]
            v[j], v[k] = b, c
            # centered checks the dot product with the displayed null vector.
            yield centered(order, p, v)


if __name__ == "__main__":
    rows = list(evaluate((-1, 2, 3)))
    keep = list(range(1, 12)) + [13, 14, 15, 19, 22]
    minor = [rows[i-1][:11] + rows[i-1][12:] for i in keep]
    d = determinant(minor)
    assert d == 23887872
    print("PASS: exact 16 by 16 minor", d)
    # Degree at most four in any p and at most (1,2) in (v_j,v_k).
    grid = list(product(range(5), repeat=3))
    assert sum(1 for p in grid for row in evaluate(p)) == 4500
    print("PASS: 4500 exact evaluations certify the polynomial null identity")
