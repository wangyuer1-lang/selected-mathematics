"""First character degrees in the direct sum of d cyclotomic summands."""
from collections import Counter, deque
from math import comb


def first_cost(p, d):
    # Add one linear weight per step. Encode the characters in base p.
    origin = (0,) * d
    distance = {origin: 0}
    queue = deque([origin])
    while queue:
        v = queue.popleft()
        for i in range(d):
            for a in range(1, p):
                w = v[:i] + ((v[i]+a) % p,) + v[i+1:]
                if w not in distance:
                    distance[w] = distance[v] + 1
                    queue.append(w)
    assert len(distance) == p**d
    counts = Counter(distance.values())
    assert counts == {k: comb(d, k)*(p-1)**k for k in range(d+1)}
    assert distance[(1,)*d] == d
    return [counts[k] for k in range(d+1)]


if __name__ == "__main__":
    for p in (2, 3, 5):
        for d in range(1, 6):
            print("p =", p, "d =", d, "first-degree counts", first_cost(p, d))
