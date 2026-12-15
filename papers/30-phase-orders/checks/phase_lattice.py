"""Exact support-specific phase diagnostics for real finite-group signals.

All calculations use integer or rational arithmetic. Run with --help for
the JSON interface. The split search can be exponential in the number of
short relations. Examples in the paper are small enough to run directly.
"""
from fractions import Fraction
from itertools import combinations, product
from math import prod
import argparse
import json


def hnf(rows):
    """Canonical row Hermite form. Pivots are positive, increasing by column."""
    rows = [list(row) for row in rows if any(row)]
    if not rows:
        return ()
    r = 0
    for j in range(len(rows[0])):
        for i in range(r, len(rows)):
            if rows[i][j]:
                rows[r], rows[i] = rows[i], rows[r]
                break
        else:
            continue
        for i in range(r+1, len(rows)):
            while rows[i][j]:
                q = rows[r][j] // rows[i][j]
                rows[r] = [a-q*b for a,b in zip(rows[r], rows[i])]
                rows[r], rows[i] = rows[i], rows[r]
        if rows[r][j] < 0:
            rows[r] = [-a for a in rows[r]]
        for i in range(r):
            q = rows[i][j] // rows[r][j]
            if q:
                rows[i] = [a-q*b for a,b in zip(rows[i], rows[r])]
        r += 1
    return tuple(tuple(a) for a in rows[:r])


def residual(x, basis):
    x = list(x)
    for row in basis:
        i = next(j for j,z in enumerate(row) if z)
        q = x[i] // row[i]
        if q:
            x = [a-q*b for a,b in zip(x,row)]
    return tuple(x)


def coordinates(x, full):
    out = []
    x = list(x)
    for i, row in enumerate(full):
        q, r = divmod(x[i],row[i])
        if r:
            raise ValueError('vector outside the relation group')
        x = [a-q*b for a,b in zip(x,row)]
        out.append(q)
    if any(x):
        raise ValueError('invalid basis')
    return tuple(out)


def index(basis):
    return prod(row[i] for i,row in enumerate(basis))


def torsion(rows):
    # The image of the transpose in Z^r has index the gcd of maximal minors.
    return index(hnf(zip(*rows))) if rows else 1


def binary_rank(rows, width):
    data = [sum((z & 1) << i for i,z in enumerate(row)) for row in rows]
    r = 0
    for bit in range(width):
        p = next((i for i in range(r,len(data)) if data[i] >> bit & 1),None)
        if p is None:
            continue
        data[p],data[r] = data[r],data[p]
        for i in range(r+1,len(data)):
            if data[i] >> bit & 1:
                data[i] ^= data[r]
        r += 1
    return r


def circuits(rows):
    """Return rank and number of components of the nonloop vector matroid."""
    basis = {}
    parent = []

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for raw in rows:
        if not any(raw):
            continue
        v = list(map(Fraction, raw))
        x = [Fraction(0)]*len(parent)
        for j in sorted(basis):
            row, rel = basis[j]
            if not v[j]:
                continue
            factor = v[j]
            v = [a-factor*b for a,b in zip(v,row)]
            for i,b in enumerate(rel):
                x[i] -= factor*b
        if any(v):
            j = next(i for i,z in enumerate(v) if z)
            d = v[j]
            parent.append(len(parent))
            basis[j] = ([a/d for a in v], [a/d for a in x+[Fraction(1)]])
        else:
            # Union exactly the basis elements in the fundamental circuit.
            nz = [i for i,z in enumerate(x) if z]
            for i in nz[1:]:
                parent[find(i)] = find(nz[0])
    return len(parent), len({find(i) for i in range(len(parent))})


def unit(size, pos, val=1):
    return tuple(val if i == pos else 0 for i in range(size))


def signed_ball(dim, radius):
    if dim == 0:
        yield ()
        return
    for v in range(-radius,radius+1):
        for tail in signed_ball(dim-1,radius-abs(v)):
            yield (v,)+tail


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def length(r):
    return sum(map(abs,r))


class PhaseModel:
    def __init__(self, moduli, pairs=(), involutions=()):
        self.moduli = tuple(moduli)
        if not all(type(j) is int and j >= 2 for j in self.moduli):
            raise ValueError('cyclic factors must be integers at least 2')
        self.n, self.t = len(pairs), len(involutions)
        m = self.m = self.n+self.t
        self.generators = []
        seen = {(0,)*len(self.moduli)}
        for i,x in enumerate(list(pairs)+list(involutions)):
            if len(x) != len(self.moduli) or any(type(z) is not int for z in x):
                raise ValueError('wrong generator format')
            r = tuple(a%d for a,d in zip(x,self.moduli))
            inv = tuple((-a)%d for a,d in zip(x,self.moduli))
            if r in seen or (r == inv) != (i >= self.n):
                raise ValueError('zero, duplicate, opposite, or misclassified generator')
            seen.update((r,inv))
            self.generators.append(r)

        # Integral lifts. The first block tracks residues before reduction.
        l = len(self.moduli)
        graph = [v + unit(m,i) for i,v in enumerate(self.generators)]
        graph += [unit(l,i,z)+(0,)*m for i,z in enumerate(self.moduli)]
        self.full = tuple(row[l:] for row in hnf(graph) if not any(row[:l]))
        if len(self.full) != m:
            raise ValueError('failed to find a full lattice')
        self.order = index(self.full)
        self.even = tuple(unit(m,i,2) for i in range(self.n,m))
        self.cache_radius = -1
        self.cache = []

    def relations(self, k):
        if self.cache_radius >= k:
            return [row for d,row in self.cache if d <= k]
        out = []
        for j in range(min(self.t,k)+1):
            for subset in combinations(range(self.t),j):
                bits = tuple(int(i in subset) for i in range(self.t))
                for p in signed_ball(self.n,k-j):
                    if p < (0,)*self.n or (not any(p) and not j):
                        continue
                    r = p+bits
                    if all(dot(r,col)%d == 0 for col,d in zip(zip(*self.generators),self.moduli)):
                        out.append((length(r),r))
        self.cache = sorted(out)
        self.cache_radius = k
        return [row for d,row in self.cache]

    def exceptional_split(self, rows):
        # Full generation is checked by profile() first. Prune a branch
        # whenever one side, with the other side's pure torsion, suffices.
        n = self.n
        best = None
        visited = set()

        def binary(U):
            return tuple(row for row in U if not any(row[:n]))

        def visit(U,V):
            nonlocal best
            if U > V:
                U,V = V,U
            if (U,V) in visited:
                return
            visited.add((U,V))
            tu,tv = binary(U),binary(V)
            if hnf(U+tv) == self.full or hnf(V+tu) == self.full:
                return
            # Ranks can increase only. The total rank at a leaf is n.
            lower = len(U)+len(V)-2*self.t-n
            if best is not None and lower >= best['codimension']:
                return
            for r in rows:
                if any(residual(r,U)) and any(residual(r,V)):
                    visit(hnf(U+(r,)),V)
                    visit(U,hnf(V+(r,)))
                    return
            # Some generators may belong to both sides. The rows assigned
            # while branching already span U and V, so this is an actual split.
            best = dict(codimension=lower, left_hnf=U, right_hnf=V)

        visit(self.even,self.even)
        return best

    def profile(self, k, split=True):
        if type(k) is not int or k < 2:
            raise ValueError('order must be an integer at least two')
        rows = self.relations(k)
        sub = hnf(self.even+tuple(rows))
        coords = [coordinates(row,self.full) for row in sub]
        tau = torsion(coords)
        rank,c = circuits([row[:self.n] for row in rows])
        if len(sub) != rank+self.t:
            raise AssertionError('rank inconsistency')
        d = self.n-rank
        ng = tau*(1 << max(0,c-1))
        data = dict(order=k, relation_pairs=len(rows), dimension=d,
                    torsion=tau, components=c, generic_pieces=ng,
                    oriented=(sub == self.full), generic=(d==0 and ng==1))
        if split:
            if not data['generic']:
                data.update(uniform=False,exception_codim=0)
            else:
                witness = self.exceptional_split(rows)
                data.update(uniform=(witness is None),
                            exception_codim=None if witness is None else witness['codimension'])
                if witness:
                    data['witness'] = witness
        return data

    def phase_fibre(self,k,denominator,phases):
        """Phases are expressed as multiples of 2*pi/denominator."""
        D = denominator
        if type(D) is not int or D < 1 or len(phases) != self.m:
            raise ValueError('invalid phase denominator or list length')
        if not all(type(x) is int for x in phases) or any(2*x % D for x in phases[self.n:]):
            raise ValueError('involutions require real signs and all phases must be integral residues')
        data = self.profile(k,split=False)
        rows = self.relations(k)
        M = (0,)*self.m+(D,)
        init = hnf([x+(0,) for x in self.even]+[M])
        states = {init}
        nonreal = False
        for r in rows:
            p = dot(r,phases)%D
            nonreal |= bool(2*p % D)
            new = set()
            for H in states:
                for val in {p,(-p)%D}:
                    graph = hnf(H+(r+(val,),))
                    if graph[-1] == M:
                        new.add(graph)
            states = new
        b = len(states)
        if not b:
            raise AssertionError('the input itself is a solution')
        tau,d = data['torsion'],data['dimension']
        fixed = 0
        if not nonreal:
            sub = hnf(self.even+tuple(rows))
            system = [coordinates(x,self.full) for x in sub]
            augmented = [z+(int(bool(dot(x,phases)%D)),) for z,x in zip(system,sub)]
            r2 = binary_rank(system,self.m)
            if r2 == binary_rank(augmented,self.m+1):
                fixed = 1 << (len(sub)-r2)
        return dict(lists=b, dimension=d, fixed_components=fixed,
                    pieces=(b*tau+fixed)//2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',help='JSON support description')
    parser.add_argument('--through',type=int,default=None)
    parser.add_argument('--skip-splits',action='store_true')
    parser.add_argument('--witness',action='store_true')
    opt = parser.parse_args()
    with open(opt.input,encoding='utf-8-sig') as f:
        desc = json.load(f)
    model = PhaseModel(desc['moduli'],desc.get('pairs',[]),desc.get('involutions',[]))
    limit = opt.through if opt.through is not None else desc['through']
    model.relations(limit)
    print(json.dumps(dict(generated_order=model.order,pairs=model.n,involutions=model.t)))
    for k in range(2,limit+1):
        info = model.profile(k,not opt.skip_splits)
        if not opt.witness:
            info.pop('witness',None)
        if 'phases' in desc:
            info['specified'] = model.phase_fibre(k,desc['denominator'],desc['phases'])
        print(json.dumps(info))


if __name__ == '__main__':
    main()
