"""Direct coefficient comparison over the field of two elements."""
from branches import branch, rooted

families = rooted(11)
totals = []
for d in range(2, 12):
    signatures = [frozenset(p for p, a in branch(t).items() if sum(p) <= d-2 and a%2)
                  for t in families[d]]
    assert len(set(signatures)) == len(families[d])
    totals.append(len(signatures))
assert totals == [1, 2, 4, 9, 20, 48, 115, 286, 719, 1842]
print("Two missing layers, distinct signatures at orders 2-11", totals)
