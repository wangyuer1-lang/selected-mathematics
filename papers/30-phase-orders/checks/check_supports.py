"""Cross-check the algorithms by direct root-of-unity enumeration."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import lcm, prod
from pathlib import Path
import json

from phase_lattice import PhaseModel, coordinates, dot, hnf, index, residual

HERE = Path(__file__).resolve().parent


def check(test, *args):
    if not test:
        raise AssertionError(args)


def load_support(file):
    data = json.loads((HERE/file).read_text(encoding='utf-8'))
    model = PhaseModel(data['moduli'],data['pairs'],data.get('involutions',()))
    model.relations(data['through'])
    return data,model


def flip(x,d):
    return tuple((-z)%d for z in x)


def translate_to_input(model, y, D):
    # Solve H theta = y/D over Q. A lift exists by triangularity.
    vec = [0]*model.m
    for i in reversed(range(model.m)):
        row = model.full[i]
        vec[i] = (Fraction(y[i],D)-dot(row,vec))/row[i]
    d = lcm(*(v.denominator for v in vec))
    return d,[int(v*d) for v in vec]


def grid(model,D):
    # In Hermite coordinates the first n variables are arbitrary.
    # The remaining basis rows are pure signs.
    required = [coordinates(v,model.full) for v in model.even]
    endings = [s for s in product((0,D//2),repeat=model.t)
               if all(dot(r[model.n:],s)%D == 0 for r in required)]
    for p in product(range(D),repeat=model.n):
        for s in endings:
            yield p+s


def direct(model,k,counter):
    info = model.profile(k)
    tau = info['torsion']
    if info['dimension'] or (4*tau)**model.n * 2**model.t > 100000:
        return
    rows = [coordinates(row,model.full) for row in model.relations(k)]
    D = 4*tau
    # Every solution above a fourth-root list has order dividing 4*tau.
    table = defaultdict(set)
    for y in grid(model,D):
        counter['grid characters'] += 1
        vals = tuple(dot(r,y)%D for r in rows)
        if any(z%tau for z in vals):
            continue
        key = tuple(min(z,(-z)%D)//tau for z in vals)
        table[key].add(min(y,flip(y,D)))
    for y in grid(model,4):
        vals = tuple(dot(r,y)%4 for r in rows)
        key = tuple(min(z,(-z)%4) for z in vals)
        den,phases = translate_to_input(model,y,4)
        actual = model.phase_fibre(k,den,phases)
        expected = len(table[key])
        check(actual['pieces'] == expected,model.generators,k,y,actual,expected)
        if info['uniform']:
            check(expected == 1,'uniform',info,y)
        counter['fourth-root fibres with multiplicity'] += 1
        counter['multiple answers'] += int(expected > 1)
    counter['direct support-order tests'] += 1


def check_examples():
    for file,thresholds,counts in (
            ('support27.json',(5,5,5,6),{5:4,6:1}),
            ('support128.json',(4,6,8,10),{4:2,6:2,8:2,9:2,10:1}),
            ('support_signs.json',(4,5,5,6),{4:2,5:2,6:1})):
        data,model = load_support(file)
        rows = [model.profile(k) for k in range(2,data['through']+1)]
        found = [next(r['order'] for r in rows if not r['dimension'])]
        found.extend(next(r['order'] for r in rows if r[key])
                     for key in ('oriented','generic','uniform'))
        check(tuple(found) == thresholds,found,thresholds)
        print(file,'thresholds',*found)
        print('k / dimension / torsion / matroid components / generic pieces / specified pieces / bad codim')
        for r in rows:
            k = r['order']
            particular = model.phase_fibre(k,data['denominator'],data['phases'])['pieces']
            if k in counts:
                check(particular == counts[k],r,particular)
            print(k,r['dimension'],r['torsion'],r['components'],r['generic_pieces'],
                  particular,r['exception_codim'])


def all_small():
    # Complete census for the listed groups and upper limits on n,t.
    for ds in [(n,) for n in range(2,11)]+[(2,2),(2,4),(2,2,2),(3,3),(2,6)]:
        elements = list(product(*(range(m) for m in ds)))
        inv = lambda v: tuple(-x%m for x,m in zip(v,ds))
        pairs = [v for v in elements if v<inv(v)]
        singles = [v for v in elements[1:] if v==inv(v)]
        for n in range(min(len(pairs),2)+1):
            for t in range(min(len(singles),3)+1):
                for p,s in product(combinations(pairs,n),combinations(singles,t)):
                    yield PhaseModel(ds,p,s)


def bounds(n,t,f):
    if n==0:
        return (max(2,t),)*3
    if n==1:
        return (max(f,t+(f//2 if f%2==0 else 0)),)*3
    def C(m):
        return m*(f//2)+t-int(f==3 and t>0 and m%2)
    return max(f,C(n)),max(2*f,C(n)),max(2*f,f+C(n-1))


def small_census():
    counts = Counter()
    for M in all_small():
        M.relations(max(3,M.order))
        f = next(k for k in range(2,max(3,M.order)+1)
                 if M.profile(k,False)['dimension']==0)
        bound = bounds(M.n,M.t,f)
        counts['supports'] += 1
        hits = []
        # Check monotonicity and first recovery orders.
        for k in range(f,max(bound)+1):
            p = M.profile(k)
            flags = tuple(int(p[x]) for x in ('oriented','generic','uniform'))
            check(flags == tuple(sorted(flags,reverse=True)),M.generators,p)
            if hits:
                check(all(a<=b for a,b in zip(hits[-1],flags)),M.generators,hits,p)
            hits.append(flags)
            counts['finite support-order pairs'] += 1
            if k<=f+1 and M.order <= 8 and M.n <= 2:
                direct(M,k,counts)
            if p['uniform']:
                break
        check(hits[-1][-1],M.generators,bound,p)
        first = tuple(f+next(i for i,row in enumerate(hits) if row[j]) for j in range(3))
        check(all(a<=b for a,b in zip(first,bound)),M.generators,first,bound)
        counts['oriented below generic'] += int(first[0]<first[1])
        counts['generic below uniform'] += int(first[1]<first[2])
    for file in ('support27.json','support128.json','support_signs.json'):
        data,model = load_support(file)
        for k in range(2,data['through']+1):
            direct(model,k,counts)
    for name in sorted(counts):
        print(name,counts[name])


def main():
    check_examples()
    small_census()


if __name__ == '__main__':
    main()
