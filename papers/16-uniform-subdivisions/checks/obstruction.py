"""Verify three integer relations without any rank or tree generation package."""
from collections import Counter
from math import prod
from pathlib import Path


def parse(word):
    # Each vertex gets its number in preorder.
    stack, g = [], []
    for c in word:
        if c == '(':
            v = len(g)
            g.append([])
            if stack:
                g[stack[-1]].append(v)
                g[v].append(stack[-1])
            else:
                assert v == 0
            stack.append(v)
        else:
            assert c == ')' and stack
            stack.pop()
    assert not stack and len(g) == 17
    return g


def cuts(g):
    # (size of root component, sizes of other components)
    def dp(v, p):
        R = {(1, ()): 1}
        for w in g[v]:
            if w == p:
                continue
            child = dp(w, v)
            T = Counter()
            for (a, I), x in R.items():
                for (b, J), y in child.items():
                    T[a+b, tuple(sorted(I + J))] += x*y
                    T[a, tuple(sorted(I + J + (b,)))] += x*y
            R = T
        return R
    U = Counter()
    for (a, I), x in dp(0, None).items():
        U[tuple(sorted(I + (a,)))] += x
    assert sum(U.values()) == 2**(len(g)-1)
    return U


def messages(g, y=2, z=3):
    # Return size, rooted and unrestricted connected-set values.
    def side(i, j):
        a = [side(k, i) for k in g[i] if k != j]
        S = y * prod(z+s for n, s, c in a)
        C = S + sum(c + (z-1)*s for n, s, c in a)
        return 1 + sum(n for n, s, c in a), S, C
    D = {(i, j): side(i, j) for i in range(len(g)) for j in g[i]}
    def J(k):
        return ((1-y-z)*sum(s for n, s, c in D.values() if n <= k)
                + sum(c for n, s, c in D.values() if n == k+1))
    small = sorted(n for n, _, _ in D.values() if 2*n < len(g))
    return J, small, side(0, None)[1], max(D[j, 0][0] for j in g[0])


def order8():
    edges = ["01 12 14 05 07 23 56", "01 12 04 07 23 45 56",
             "01 12 14 05 23 56 67", "01 12 13 04 06 45 67"]
    tables, values = [], []
    for e in edges:
        g = [[] for _ in range(8)]
        for u, v in e.split():
            i, j = int(u), int(v)
            g[i].append(j)
            g[j].append(i)
        tables.append(cuts(g))
        values.append(messages(g)[0](3))
    assert values == [232, -312, 136, -312]
    assert tables[0] + tables[1] == tables[2] + tables[3]
    assert len({tuple(sorted(t.items())) for t in tables}) == 4
    print("PASS: order eight, J at (2,3):", values)


def order17():
    sums = [Counter() for _ in range(3)]
    v = [[0]*3 for _ in range(3)]
    data = Path(__file__).with_name("relations.txt").read_text("ascii").splitlines()
    assert len(data) == 127
    for row in data:
        code, *r = row.split()
        assert len(r) == 3
        g = parse(code)
        U = cuts(g)
        J, small, root, largest = messages(g)
        assert largest == 8 and small == [1]*8 + [2, 2, 3, 4, 5, 6, 7, 8]
        for j, c in enumerate(map(int, r)):
            for part, multiplicity in U.items():
                sums[j][part] += c*multiplicity
            for i, val in enumerate([J(7), J(8), root]):
                v[i][j] += c*val
    assert all(not any(s.values()) for s in sums)
    assert v == [[-11520, -864, -6048], [44640, 80352, 133056], [3240, 42768, -4536]]
    det = sum(v[0][i]*(v[1][(i+1)%3]*v[2][(i+2)%3]-v[2][(i+1)%3]*v[1][(i+2)%3])
              for i in range(3))
    assert det == 59234278440960
    print("PASS: three exact signed relations on 127 trees, determinant", det)


if __name__ == "__main__":
    order8()
    order17()
