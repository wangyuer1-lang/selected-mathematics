"""Exact finite checks for ACR-F01. Python 3.10+, standard library.
These checks are not premises of the theorem. Run with assertions enabled.
"""
from itertools import combinations_with_replacement
from math import lcm, comb
import sys

if not __debug__:
    raise RuntimeError("Run without -O")


def quotient_checks():
    # k >= 7. Test the two short lists of admissible integer inequalities.
    # The proof, not this finite loop, handles unbounded r,p.
    odd, even = set(), set()
    for k in range(7, 301):
        r = k // 2
        for p in range(3, 101):
            lo = (r-1)*(p-1)+2
            hi = 10*k*k*p // (30*k-1)
            if k % 2 == 0:
                for q in range(lo, hi+1):
                    assert (p, q) == (3, k)
                    even.add(k)
            else:
                assert r*(p-1)+2 > hi
                for q in range(lo, hi+1):
                    for c in range((p+1)//2, q-(r-1)*(p-1)):
                        if p == 3:
                            assert (q, c) == (k, 2)
                        else:
                            odd.add((k,p,q,c))
    assert odd == {(7,4,9,2),(7,6,14,3),(9,4,12,2)}
    assert len(even) == 147
    print("Orders 7 to 300, p=3..100. Residual nontrivial tuples:", sorted(odd))

    # k = 6. Quotient at large hole density and two smaller periods.
    large, small, middle = [], [], []
    for q in range(1,101):
        for p in range(1,q+1):
            if 49999*q <= 100000*p and 2*p <= q:
                assert 2*p == q
                large.append((q,p))
            if q <= 20 and 49999*q <= 100000*p and p+(q//2+1) <= q+1:
                assert p == (q+1)//2
                small.append((q,p))
            if q <= 5 and 49999*q <= 100000*p < 55000*q:
                middle.append((q,p))
    assert middle == [(2,1),(4,2)]
    print("Order six, quotient checks:",len(large),len(small),middle)

    # k = 5. Raw numerical inequalities before rounding. Test all feasible
    # integer projections at index < 100, including q not divisible by five.
    pairs = triples = exits = 0
    for q in range(1,100):
        for a in range(1,q+1):
            for b in range(1,q+1):
                if (a+b-1)*100000 > 40001*q:
                    continue
                if min(a,b,2*a-b,2*b-a)*100000 >= 19998*q:
                    assert a == b == (q+4)//5
                    assert (b*100000+19998*q+99999)//100000 == 2*a
                    pairs += 1
                # a=alpha, b=p. The smallest l equals a+b-1.
                if (b+1)*100000 < 19998*q or (2*a-b)*100000 < 19998*q:
                    continue
                if 2*(a+b-1)*100000 <= 100000+20003*q:
                    assert b == 1 and 2*(a+b-1)*5 == q+5 and q % 2
                    exits += 1
                if a == 1 or (q == 10 and b == 1 and a == 4):
                    continue
                L = b+1+(19998*q+99999)//100000
                assert L > a
                for t in range((L+1)//2, a):
                    triples += 1
                    j = q//5
                    if q % 5:
                        assert t == j+1 == a-1 and L == 2*t
                    else:
                        assert b == j-1
                        if t == j:
                            assert L == 2*t
                        else:
                            assert t == j+1 and j >= 3 and a == j+2
                            for h in range(L-t,t+1):
                                if t % h == 0 and q % h == 0:
                                    assert h == t
    print("Order five. Two-triangle pairs, one-triangle triples, confined-leg cases:",
          pairs,triples,exits)


def deleted(k,m=10):
    # Phase lattice in units of 2*pi/L. Multiplicities are unnecessary
    # because every represented phase pair must pass the same test.
    L = lcm(4*k,2*m)
    entries = []
    for x in range(m):
        if x not in (1,m-1):
            entries.append((0,x,0,x*(L//m)))
        if x not in (0,3):
            t = L//(4*k) + x*(L//(2*m))
            entries.extend([(1,x,t,t),(-1,-x,-t,-t)])
    assert len(entries) == 3*m-6
    states = {(0,0,0,0)}
    count = 0
    for j in range(1,k+2):
        states = {((a+aa)%k,(x+xx)%m,(u+uu)%L,(v+vv)%L)
                  for a,x,u,v in states for aa,xx,uu,vv in entries}
        count += len(states)
        diff = [(u,v) for a,x,u,v in states if a == x == 0
                and (u-v)%L and (u+v)%L]
        assert bool(diff) == (j == k+1)
    print(f"Deleted slices k={k}, m={m}: {count} states, first separation {k+1},"
          f" {len(diff)} distinct separating phase pairs mod {L}")


def integer_example():
    # Additional independent spatial check of the full-slice integer example
    # in Wang's local D01, Corollary on rational boundary signals.
    p = [-3,-2,1,3,2,-1]
    n = 2*len(p)
    def signal(sign):
        return [4+p[x//2]+sign*(-1)**x for x in range(n)]
    f,g = signal(1),signal(-1)
    def moments(seq, terms):
        total = 0
        for t in range(n):
            for sign in (-1,1):
                z = seq[t]
                for h in terms:
                    z *= seq[(t+sign*h)%n]
                total += z
        return total
    count = 0
    for j in range(1,7):
        for offsets in combinations_with_replacement(range(n),j-1):
            assert moments(f,offsets) == moments(g,offsets)
            count += 1
    assert count == comb(n+5,5)
    witness = [moments(a,(0,0,0,0,0,1)) for a in (f,g)]
    assert witness == [5107840,5110720]
    print("D01 integer example, k=6. Spatial entries through six:",count,
          "order-seven numerators:",witness)


if __name__ == "__main__":
    print("Python",sys.version.split()[0])
    quotient_checks()
    for k in (5,6,7,8,9,10,11,12):
        deleted(k)
    integer_example()
    print("PASS")
