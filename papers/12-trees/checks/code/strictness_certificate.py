
from collections import Counter

G = [(0,1),(1,2),(2,3),(1,4),(0,5),(0,6),
     (6,7),(6,8),(8,9),(9,10),(0,11),(8,11)]
H = [(0,1),(1,2),(2,3),(1,4),(0,5),(5,6),
     (6,7),(5,8),(5,9),(9,10),(0,11),(9,11)]
CG = {(0,6),(6,8),(0,11),(8,11)}
CH = {(0,5),(5,9),(0,11),(9,11)}

def certificate(edges, cycle):
    U, typed = Counter(), Counter()
    for mask in range(1 << len(edges)):
        parent = list(range(12))
        def find(v):
            while parent[v] != v:
                parent[v] = parent[parent[v]]
                v = parent[v]
            return v
        retained = []
        for j, (v, w) in enumerate(edges):
            if mask >> j & 1:
                parent[find(v)] = find(w)
                retained.append((v, w))
        sizes = Counter(find(v) for v in range(12))
        part = tuple(sorted(sizes.values()))
        nullity = len(retained) - 12 + len(part)
        U[part, nullity] += 1
        if nullity == 0:
            c = sum(edge in cycle for edge in retained)
            typed[part, c, len(retained)-c] += 1
    return U, typed

ug, fg = certificate(G, CG)
uh, fh = certificate(H, CH)
assert ug == uh and len(ug) == 115
assert sum(ug.values()) == 4096
assert fg[(1,2,3,6), 0, 8] == 1
assert fh[(1,2,3,6), 0, 8] == 0
print("equal U; distinct classified forest polynomials")
