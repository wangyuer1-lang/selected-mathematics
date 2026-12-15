"""Finite checks of the phase dimension by exact integer row operations."""
from itertools import product
from math import gcd, prod
from collections import Counter


def factorizations(n, divisor=1):
    """Invariant factors of every abelian group of order n."""
    if n == 1:
        yield ()
        return
    for d in range(max(2, divisor), n+1, divisor):
        if n % d == 0:
            for tail in factorizations(n//d, d):
                yield (d,)+tail


class Group:
    def __init__(self, factors):
        self.factors = factors
        self.n = prod(factors)
        elts = list(product(*(range(d) for d in factors)))
        index = {x:i for i,x in enumerate(elts)}
        self.add = [[index[tuple((a+b) % d for a,b,d in zip(x,y,factors))]
                     for y in elts] for x in elts]
        self.inv = [row.index(0) for row in self.add]

    def supports(self):
        orbits = [set((i,self.inv[i])) for i in range(1,self.n)
                  if i <= self.inv[i]]
        for selected in product((0,1), repeat=len(orbits)):
            yield {0}.union(*(p for p,v in zip(orbits,selected) if v))

    def equals_cross(self, S, d, index):
        H = {h for h in S if all(self.add[h][x] in S for x in S)}
        if len(H)*index != self.n:
            return False
        covered = set(H)
        reps = []
        for x in sorted(S):
            if x in covered:
                continue
            reps.append(x)
            covered.update(self.add[x][h] for h in H)
            covered.update(self.add[self.inv[x]][h] for h in H)
        return len(reps) == d and len(S) == len(H)*(2*d+1)


def add_row(basis, row):
    """Fraction-free elimination over Q. Entries stay integral."""
    for i, a in enumerate(row):
        if not a:
            continue
        if i not in basis:
            basis[i] = row[:]
            return True
        old = basis[i]
        b = old[i]
        row[:] = [b*z-a*w for z,w in zip(row,old)]
        div = gcd(*row)
        if div > 1:
            row[:] = [z//div for z in row]
    return False


def drops(g, S, largest):
    # A variable records the gain on a pair. Involutions have real gain 0.
    pairs = [x for x in S if x < g.inv[x]]
    d = len(pairs)
    zero = (0,)*d
    var = {}
    for i,x in enumerate(pairs):
        var[x] = tuple(int(i == j) for j in range(d))
        var[g.inv[x]] = tuple(-z for z in var[x])
    # One shortest path per reachable vertex.
    path = {0:zero}
    dist = {0:0}
    order = [0]
    constraints = []
    for x in order:
        for a in S:
            y = g.add[x][a]
            value = tuple(p+q for p,q in zip(path[x],var.get(a,zero)))
            if y not in dist:
                dist[y] = dist[x]+1
                path[y] = value
                order.append(y)
            length = dist[x]+1+dist[y]
            if length <= largest and x < y and value != path[y]:
                constraints.append((length, [p-q for p,q in zip(value,path[y])]))
    basis = {}
    counts = Counter()
    for length,row in sorted(constraints):
        if add_row(basis, row):
            counts[length] += 1
            if len(basis) == d:
                break
    return d, counts


def targeted():
    count = 0
    for k,N,steps in ((4,27,(1,4,10)),(5,38,(1,7,11)),
                      (6,70,(1,16,25)),(7,92,(1,9,39)),
                      (8,145,(1,9,61))):
        for h in (1,2,3):
            g = Group((N,h))
            residues = {0}.union(steps, {N-a for a in steps})
            support = {i for i in range(g.n) if i//h in residues}
            dim,drop = drops(g,support,k+1)
            dim -= sum(drop[j] for j in range(1,k+1))
            if dim != 3 or drop[k+1] == 0:
                raise AssertionError((k,h,dim,drop))
            if not g.equals_cross(support,3,N):
                raise AssertionError(('targeted',k,N,h))
            count += 1
    print('targeted cyclic quotients with kernel sizes 1, 2, 3',count)


def main():
    D3 = (27,38,70,92,144,178,260,304,421,486,635)
    cases = Counter()
    for n in range(2,18):
        for ds in factorizations(n):
            g = Group(ds)
            cases['groups'] += 1
            for S in g.supports():
                cases['supports'] += 1
                dim, drop = drops(g, S, 14)
                for k in range(1,15):
                    dim -= drop[k]
                    if k < 4:
                        continue
                    cases['support-order pairs'] += 1
                    q = k+1
                    volumes = (q,(q*q+1)//2,D3[k-4])
                    for d,V in enumerate(volumes,1):
                        if dim < d:
                            break
                        gap = (2*d+1)*n-V*len(S)
                        if gap < 0:
                            raise AssertionError((ds,S,k,d,dim,gap))
                        if gap == 0:
                            if dim != d or not g.equals_cross(S,d,V):
                                raise AssertionError(('equality',ds,S,k,d,dim))
                            cases['equality d='+str(d)] += 1
    targeted()
    for key in sorted(cases):
        print(key,cases[key])


if __name__ == '__main__':
    main()
