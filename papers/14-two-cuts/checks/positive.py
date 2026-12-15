"""Test one positive ordered three-state evaluation on circular lists of trees.
Generates the lexicographically greatest cyclic representative and prunes reflections.
The integer arithmetic uses the weights h=(7,7,1), x=(3,2,1).
"""

from collections import Counter


def times(A, B):
    a, b, c, d, e, f, g, h, i = A
    j, k, l, m, n, o, p, q, r = B
    return (
        a * j + b * m + c * p,
        a * k + b * n + c * q,
        a * l + b * o + c * r,
        d * j + e * m + f * p,
        d * k + e * n + f * q,
        d * l + e * o + f * r,
        g * j + h * m + i * p,
        g * k + h * n + i * q,
        g * l + h * o + i * r,
    )


def run(N=18):
    roots = []
    weights = []

    def add(total, left, low, u, v, w):
        if left == 0:
            roots.append(total)
            weights.append((3 * u, 2 * u, u, 2 * v, 2 * v, v, w, w, w))
            return
        for j in range(low, len(roots)):
            if roots[j] > left:
                break
            a, b, c, d, e, f, g, h, i = weights[j]
            add(total, left - roots[j], j, u * (a + d + g), v * (b + e + h), w * (c + f + i))

    for total in range(1, N - 1):
        add(total, total - 1, 0, 7, 7, 1)
    seen = [set() for _ in range(N + 1)]
    number = Counter()
    collisions = Counter()
    for length in range(3, N + 1):
        word = [0] * length

        def search(pos, period, rem, M):
            if pos == length:
                if length % period:
                    return
                for j in range(period):
                    if word[j] != word[0]:
                        continue
                    for i in range(1, period):
                        letter = word[(j - i) % period]
                        if letter > word[i]:
                            return
                        if letter < word[i]:
                            break
                n = N - rem
                val = M[0] + M[4] + M[8]
                number[n] += 1
                if val in seen[n]:
                    collisions[n] += 1
                    if collisions[n] <= 5:
                        print("Repeated value", n, val, word, flush=True)
                seen[n].add(val)
                return
            top = word[pos - period] if pos else len(roots) - 1
            lim = rem + pos - length + 1
            for j in range(top + 1):
                if roots[j] > lim:
                    break
                word[pos] = j
                search(
                    pos + 1,
                    period if j == top and pos else pos + 1,
                    rem - roots[j],
                    weights[j] if not pos else times(M, weights[j]),
                )

        search(0, 0, N, None)
    for n in range(3, N + 1):
        print(n, number[n], len(seen[n]), collisions[n])
    return number, collisions


from math import gcd


def burnside(N):
    # Rooted tree recurrence from a multiset of children, using the log derivative.
    t = [0] * (N + 1)
    t[1] = 1
    for j in range(2, N + 1):
        x = sum(
            t[j - i] * sum(d * t[d] for d in range(1, i + 1) if i % d == 0)
            for i in range(1, j)
        )
        t[j], rem = divmod(x, j - 1)
        assert not rem

    def orbit_series(L):
        # Fixed lists have one repeated rooted tree per orbit on the cycle.
        p = [1] + [0] * N
        for size in L:
            p = [
                sum(t[m] * p[n - size * m] for m in range(1, n // size + 1))
                for n in range(N + 1)
            ]
        return p

    count = Counter()
    for k in range(3, N + 1):
        total = [0] * (N + 1)
        for step in range(k):
            g = gcd(k, step)
            a = orbit_series([k // g] * g)
            fixed = sum((2 * i - step) % k == 0 for i in range(k))
            b = orbit_series([1] * fixed + [2] * ((k - fixed) // 2))
            for n in range(k, N + 1):
                total[n] += a[n] + b[n]
        for n in range(k, N + 1):
            assert total[n] % (2 * k) == 0
            count[n] += total[n] // (2 * k)
    return count


if __name__ == "__main__":
    counts, collisions = run(18)
    expected = burnside(18)
    assert counts == expected and not collisions
    print("Total", sum(counts.values()))
    print(
        "PASS: ordered three-state evaluation through 18 vertices and independent orbit counts"
    )
