"""Exact finite checks for ACR-A03B. Python >= 3.10, no external packages."""
from collections import defaultdict
from itertools import combinations, product
from math import comb, factorial, exp, sqrt, pi, e
from random import Random

rng = Random(66422026)


def subs(m):
    s = m
    while True:
        yield s
        if not s:
            break
        s = (s-1) & m


def parity_bitset(x):
    while x:
        t = x & -x
        yield t.bit_length()-1
        x ^= t


def binary_rank(rows):
    piv = {}
    for row in rows:
        while row:
            i = row.bit_length()
            if i not in piv:
                piv[i] = row
                break
            row ^= piv[i]
    return len(piv)


def sets(n, k):
    if k < 0 or k > n:
        return []
    return [sum(1 << j for j in c) for c in combinations(range(n), k)]


def all_inclusions():
    blocks = low = 0
    for n in range(14):
        layer = [sets(n, k) for k in range(n+1)]
        for p in range(n+1):
            # A row for each larger set B with all p-subsets marked.
            units = {v: 1 << i for i,v in enumerate(layer[p])}
            rows = [[] for _ in range(n+1)]
            for k in range(p+1, n+1):
                for b in layer[k]:
                    row = 0
                    for a in subs(b):
                        row |= units.get(a, 0)
                    rows[k-p].append(row)
            for T in (2,4,8,16):
                blocks += 1
                dim = len(units)-binary_rank(x for r in rows[1:T] for x in r)
                pos = max(0,comb(n,p)-comb(n,p+1))
                err = sum(comb(n,i) for i in range(1+(n-T)//2))
                assert dim <= pos+err
                if p*2 >= n:
                    continue
                low += 1
                cols = [sum(units[b] for b in units if b & a == a)
                        for a in sets(n, p-T+1)]
                assert all((r & v).bit_count() % 2 == 0
                           for rlist in rows[1:T] for r in rlist for v in cols)
                assert dim == binary_rank(cols)
    print('inclusion kernels (L <= 13):',blocks, 'blocks,',low,
          'equalities below middle')


def mob(v):
    a = v[:]
    i = 1
    while i < len(a):
        for j in range(len(a)):
            if j & i:
                a[j ^ i] ^= a[j]
        i *= 2
    return a


def wal(v):
    a = v[:]
    i = 1
    while i < len(a):
        for j in range(len(a)):
            if not (j & i):
                a[j], a[j+i] = a[j]+a[j+i], a[j]-a[j+i]
        i *= 2
    return a


def ext(A,B):
    out = set()
    for a in A:
        for b in B:
            if not (a&b):
                out.symmetric_difference_update([a|b])
    return out


def divided(A, bound):
    out = [{0}] + [set() for _ in range(bound)]
    for a in A:
        assert a > 0
        for j in range(bound,0,-1):
            out[j] ^= {a|b for b in out[j-1] if not (a&b)}
    return out


def divided_checks():
    count = 0
    for n in range(3,11):
        M = 1 << n
        for _ in range(10):
            # Integral lift in u basis, then multiply in the Walsh domain.
            uv = [rng.randrange(-3,4)*(1 << max(0,2-m.bit_count()))
                  for m in range(M)]
            a = [v*((-2)**m.bit_count()) for m,v in enumerate(uv)]
            for i in range(n):
                for m in range(M):
                    if (m>>i)&1:
                        a[m] += a[m^(1<<i)]
            assert all(t%4==0 for t in a)
            dp = divided({m for m,v in enumerate(uv) if v%2},7)
            for k in range(1,8):
                den = M*(factorial(k)&-factorial(k))  # odd denominator is 1 modulo two
                prod = wal([t**k for t in a])
                assert all(t%den==0 for t in prod)
                mod = mob([(t//den)&1 for t in prod])
                assert dp[k] == {m for m,v in enumerate(mod) if v}
                count += 1
    print('divided powers compared with integer Walsh products:', count)


def high_alignment():
    n=6
    Q = {3,12,48}
    layer = sets(n,2)
    good = []
    for pattern in range(1<<len(layer)):
        H = {layer[i] for i in parity_bitset(pattern)}
        if divided(H,2)[2] == ext(H,Q):
            good.append(pattern)
    assert good == [0]
    print('quadratic parts of rank-6 alignment checked:',1<<len(layer),
          'survivors:',len(good))


def original_binaries():
    n=4
    M=1<<n
    seen=set()
    hist=defaultdict(int)
    for x in range(1<<M):
        if x in seen:
            continue
        ones = list(parity_bitset(x))
        orbit = {sum(1<<(a^b) for a in ones) for b in range(M)}
        seen.update(orbit)
        signature = (len(ones),) + tuple((x & sum(1<<(a^b) for a in ones)).bit_count()%4
                                        for b in range(1,M))
        hist[signature]+=1
    assert len(seen)==1<<M
    for parity in [1,0]:
        counts = [v for k,v in hist.items() if k[0]%2==parity]
        if parity:
            assert max(counts)==1
        print('d=4 mod 4 weight parity',parity,'orbits',sum(counts),
              'records',len(counts),'largest list',max(counts))


def masks():
    cases=0
    # Generate actual common-annihilator elements, not only their dimensions.
    for n,T in [(8,4),(10,4),(12,4),(16,8)]:
        Q={3<<i for i in range(0,n-1,2)}
        R=n//2
        D=divided(Q,T-1)
        for _ in range(15):
            A=ext(D[T-1], {0}|{1<<rng.randrange(n) for k in range(4)})
            H={sum(1<<(i+rng.randrange(2)) for i in range(0,2*R,2))
               for _ in range(3)}
            f=A^H
            z=Q^f
            assert all(not ext(f,g) for g in D[1:])
            Dz=divided(z,T-1)
            assert all(not ext(f,g) for g in Dz[1:])
            assert all(m.bit_count()>=R for m in D[-1]^Dz[-1])
            cases+=1
    print('nonlinear-to-linear mask tests:',cases)


if __name__ == '__main__':
    original_binaries()
    high_alignment()
    divided_checks()
    masks()
    all_inclusions()
    print('limiting constant with rank allowance:',format(4/sqrt(2*pi*e)+.04/sqrt(2*pi),'.10f'))
    print('All finite checks passed.')
