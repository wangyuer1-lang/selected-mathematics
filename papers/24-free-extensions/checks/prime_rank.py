"""Finite checks for the sharp free-extension bound. Standard Python 3.10+.
No enumeration here is used in proving the general theorems.
"""
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod
from pathlib import Path
from collections import Counter
import hashlib, json, sys

if not __debug__:
    raise RuntimeError("Run without optimization so that assertions are checked.")


def exps(c, n):
    if c == 1:
        yield (n,)
    else:
        for j in range(n+1):
            for t in exps(c-1, n-j):
                yield (j,) + t


def rank(rows, p):
    piv = {}
    for row in rows:
        x = [u % p for u in row]
        while any(x):
            j = next(k for k, u in enumerate(x) if u)
            if j not in piv:
                b = pow(x[j], -1, p)
                piv[j] = [(t*b) % p for t in x]
                break
            x = [(t-x[j]*b) % p for t,b in zip(x,piv[j])]
    return len(piv)


def projective(c, p):
    for j in range(c):
        for rest in product(range(p), repeat=c-j-1):
            yield (0,)*j+(1,)+rest


def expand(rows, mult, p):
    h = len(rows[0])
    terms = {(0,)*h: 1}
    for v,m in zip(rows,mult):
        for _ in range(m):
            d = {}
            for b,t in terms.items():
                for j,u in enumerate(v):
                    if u:
                        a = b[:j]+(b[j]+1,)+b[j+1:]
                        d[a] = (d.get(a,0) + t*u) % p
            terms = {k:v for k,v in d.items() if v}
    return terms


def extract(terms, p):
    return {tuple(j//p for j in a):t for a,t in terms.items()
            if all(j % p == p-1 for j in a)}


def split(rows, p):
    """Components via minimal dependent sets, independent of the coefficient test."""
    s = len(rows)
    d = [i for i in range(s)]
    circuits = []
    for j in range(2,len(rows[0])+2):
        for inds in combinations(range(s),j):
            mask = sum(1 << k for k in inds)
            if any(m & mask == m for m in circuits):
                continue
            if rank((rows[k] for k in inds),p) < j:
                circuits.append(mask)
                ids = {d[k] for k in inds}
                key = min(ids)
                d = [key if u in ids else u for u in d]
    return sum(t > 1 for t in Counter(d).values())


def all_lists(h, p):
    hist = Counter()
    for rows in combinations_with_replacement(projective(h,p), h+p):
        if rank(rows,p) < h:
            continue
        parts = split(rows,p)
        ct = extract(expand(rows, [p-1]*len(rows), p), p)
        assert bool(ct) == (parts == 1), (p,rows,ct,parts)
        hist[parts] += 1
    return dict(rank=h, p=p, spanning=sum(hist.values()),
                by_number_of_nontrivial_components=dict(sorted(hist.items())))


V = [(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,0,-1),(0,1,-1)]
GALE = [(-1,-1,0),(1,0,-1),(0,1,1),(1,0,0),(0,1,0),(0,0,1)]
# Use an explicit order so that the certificate is easy to read.
OUT = [(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)]


def test_linear(terms, i, j, p):
    return sum(v * pow((u[i]+1)*(u[i]+u[j]+2),-1,p)
               for u,v in terms.items()) % p


def cartier_six(b,p):
    """Evaluate the coefficient formula. Only one summation index is free."""
    q = p-1
    a,d,e = [q-x for x in b[:3]]
    coef = prod(factorial(x) for x in b) % p
    ans = [0]*6
    for i in range(a+1):
        j = (a-i+d-b[3]) % p
        l = (i+e-b[4]) % p
        if j>d or l>e:
            continue
        assert (j+l-b[5]) % p == 0
        v = ((a-i+d-j-b[3])//p,(i+e-l-b[4])//p,(j+l-b[5])//p)
        k = OUT.index(v)
        ans[k] = (ans[k]+coef*(-1)**(a+j)*comb(a,i)*comb(d,j)*comb(e,l)) % p
    return ans


def six(p):
    n = p-3
    mons = list(exps(3,n))
    scalar = [factorial(n)//prod(factorial(i) for i in m) for m in mons]
    all_tests = []
    for i,j in [(0,1),(0,2)]:
        all_tests.append([test_linear({x:1},i,j,p) for x in mons])
    for a,b in product(range(3),repeat=2):
        assert sum(v[a]*l[b] for v,l in zip(V,GALE)) == 0
    assert rank(GALE,p)==rank(V,p)==3
    planes = set()
    for v,w in combinations(V,2):
        t = [(v[(i+1)%3]*w[(i+2)%3]-v[(i+2)%3]*w[(i+1)%3]) % p for i in range(3)]
        z = pow(next(x for x in t if x),-1,p)
        planes.add(tuple(x*z % p for x in t))
    assert planes == set(product([0,1],repeat=3))-{(0,0,0)}
    powers = []
    for u in projective(3,p):
        if not all(sum(a*b for a,b in zip(q,u)) % p for q in planes):
            continue
        vec = [(k*prod(pow(x,a,p) for x,a in zip(u,m))) % p for k,m in zip(scalar,mons)]
        assert all(sum(a*b for a,b in zip(t,vec)) % p == 0 for t in all_tests)
        powers.append(vec)
    r = rank(powers,p)
    assert len(powers)==(p-3)**2
    assert r+rank(all_tests,p)==len(mons)
    hist = Counter()
    tally = 0
    sha = hashlib.sha256()
    examples = []
    for b in exps(6,n):
        terms = expand(V,b,p)
        u,v = (test_linear(terms,0,j,p) for j in [1,2])
        ct = cartier_six(b,p)
        assert ct == [0,(-u-v)%p,(-u)%p,0,v,0]
        assert any(ct), (p,b)
        if p<=5 or tally%501==0:
            # Separate full polynomial expansion in the three relation variables.
            d = extract(expand(GALE,[p-1-i for i in b],p),p)
            factor = prod(factorial(i) for i in b)
            assert ct == [factor*d.get(a,0)%p for a in OUT]
        if min(b)>0:
            hist["positive"]+=1
            hist["positive_first_zero"]+=int(u==0)
            hist["positive_both_zero"]+=int(u==v==0)
        tally += 1
        sha.update(bytes((*b,u,v,*ct)))
        if b in [(1,1,1,1,9,1),(3,1,1,3,3,3),(3,3,2,2,2,2)]:
            examples.append(dict(exponents=b, tests=[u,v], cartier=ct))
    assert tally == comb(n+5,5)
    if p==17:
        assert hist["positive"]==1287 and hist["positive_first_zero"]==109
        assert len(powers)==196 and r==118
    return dict(p=p, degree=n, dimension=len(mons), free_projective=len(powers),
                rank=r, equations=len(mons)-r, products=tally, vanished_products=0,
                positive=hist["positive"], first_zero=hist["positive_first_zero"],
                both_zero=hist["positive_both_zero"], digest=sha.hexdigest(), examples=examples)


def field_examples():
    # A nonzero scalar times (1,...,p-1) meets the target in exactly one slot.
    sharp = []
    for p in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,101]:
        lengths = [int(a!=0)+sum((a*i)%p!=1 for i in range(1,p)) for a in range(p)]
        assert set(lengths)=={p-1}
        sharp.append((p,min(lengths)))
    # F_4 = F_2[t]/(t^2+t+1), encoded a+bt -> a+2b.
    def times(u,v):
        a,b = u&1,u>>1
        c,d = v&1,v>>1
        return (a*c ^ b*d) + 2*(a*d ^ b*c ^ b*d)
    assert times(2,2)==3 and all(times(x,y) for x in [1,2,3] for y in [1,2,3])
    lengths4 = {}
    for k in [2,3,4,5,6,17,32,101]:
        # At most k-1 terms forces one choice for each leaf, with coefficient one.
        values = {0}
        for _ in range(k-1):
            values |= {v ^ times(2,1) for v in values}
        assert 1 not in values
        lengths4[k] = sorted(values)
    return dict(prime_and_minimum=sharp, extension_root_values=lengths4)


def grid():
    p = 17
    b = (1,1,1,1,9,1)
    n = sum(b)
    U = [range(t+1) for t in b]
    denom = [[pow(prod(x-y for y in u if y!=x),-1,p) for x in u] for u in U]
    sums = [0,0]
    nonfree = 0
    count = 0
    for t in product(*U):
        x = tuple(sum(y*w for y,w in zip(row,t)) % p for row in zip(*V))
        a = prod(v[i] for i,v in zip(t,denom)) % p
        if not all(sum(v)%p for j in [1,2,3] for v in combinations(x,j)):
            nonfree += 1
        power = expand([x],[n],p)
        for i in range(2):
            sums[i] = (sums[i]+a*test_linear(power,0,i+1,p)) % p
        count += 1
    scalar = factorial(n)//prod(factorial(j) for j in b) % p
    assert sums == [0,15*scalar%p]
    return dict(grid_size=count, nonfree=nonfree, scalar=scalar, tests=sums)


def run():
    return dict(six=[six(p) for p in [3,5,7,11,13,17]],
                output_monomials=OUT, grid=grid(), fields=field_examples(),
                coefficient_tests=[all_lists(h,p) for h,p in
                                   [(2,2),(2,3),(2,5),(2,7),(3,2),(3,3)]])


if __name__ == "__main__":
    obj = run()
    file = Path(__file__).resolve().parent/'expected'/'prime_rank.json'
    assert json.loads(file.read_text(encoding='utf8')) == json.loads(json.dumps(obj))
    print("PASS. Products:",sum(s['products'] for s in obj['six']),
          "Normal lists:",sum(s['spanning'] for s in obj['coefficient_tests']))
    print("Grid:",obj['grid'])
