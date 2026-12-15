"""Exact multiset computation of all bucket sizes for paper 27.

Python 3.11+. No Java code, no graph generation, no floating point.
We compare total trees, bucket counts and maximum bucket sizes with
the published transcript. Distinctness inside each bucket must still
be checked separately.
"""
from pathlib import Path
from math import comb
from struct import unpack, pack

LOG = Path(__file__).resolve().with_name("large-marks.txt")
MAX = 31
B = 1<<64


def split_weights(n):
    # Skip the initial z, all w_j and the v_j and u_j at or above k.
    # Each call of nextLong consumes two iterations of the 48-bit RNG.
    k = (n + 4)//3
    state = (5127187 ^ 0x5DEECE66D) % (1<<48)
    def step():
        nonlocal state
        state = (state*0x5DEECE66D + 11) % (1<<48)
        return state >> 16
    for _ in range(2*(1 + 32 + 2*(33-k))):
        step()
    return [0]+[step() for j in range(32)]


def ordinary_series():
    # scalar[s][d] counts unordered lists of rooted trees of total
    # size d, with all parts of order <=s.
    scalar = [[1]+[0]*(MAX-1)]
    for s in range(1, MAX):
        f = scalar[-1]
        a = f[s-1]
        scalar.append([sum(f[d-j*s]*comb(a+j-1,j) for j in range(1+d//s))
                       for d in range(MAX)])
    return scalar


def bucket_count(scalar,n,m):
    upper = scalar[m-1][m-1]*scalar[m][n-1-m]
    return 1 << ((upper-1)//11000000).bit_length()


class Ring:
    # Nonnegative cyclic coefficient vectors packed as radix-2^64 integers.
    # The exact mass bound on each operation rules out a digit carry.
    def __init__(self,q):
        self.q = q
        self.mod = B**q - 1
        self.format = "<"+"Q"*q

    def read(self,a):
        return unpack(self.format,a.to_bytes(8*self.q,"little"))

    def write(self,coeff):
        assert all(x >= 0 for x in coeff) and sum(coeff) < B-1
        return int.from_bytes(pack(self.format,*coeff),"little")

    def mass(self,a):
        return a%(B-1)

    def plus(self,a,b):
        assert self.mass(a)+self.mass(b)<B-1
        return a+b

    def product(self,a,b):
        assert self.mass(a)*self.mass(b)<B-1
        return (a*b)%self.mod

    def rotate(self,a,t):
        return (a << (64*(t%self.q)))%self.mod

    def power_sum(self,a,j):
        if j==1:
            return a
        digits=[0]*self.q
        for r,x in enumerate(self.read(a)):
            digits[r*j%self.q] += x
        return self.write(digits)

    def lists(self,a,k):
        # Newton recurrence for complete symmetric functions of the
        # multiset having coefficient a_r copies of y^r.
        power=[0]+[self.power_sum(a,j) for j in range(1,k+1)]
        results=[1]
        for d in range(1,k+1):
            numerator=0
            for j in range(1,d+1):
                numerator=self.plus(numerator,self.product(power[j],results[d-j]))
            assert all(x%d==0 for x in self.read(numerator))
            results.append(numerator//d)
        return results


def audit(n,scalar):
    split=split_weights(n)
    groups=[bucket_count(scalar,n,m) for m in range(1,n//2+1)]
    q=max(groups)
    ring=Ring(q)
    h=[1]+[0]*(n-1)
    total=largest=0
    lines=[]
    for m,g in enumerate(groups,1):
        # A_m includes the size on the edge to a hypothetical parent.
        before=h
        a=ring.rotate(before[m-1],split[m])
        assert ring.mass(a)==scalar[m-1][m-1]
        if 2*m==n:
            # Two unordered rooted halves, retaining the central edge once.
            exact=ring.rotate(ring.lists(a,2)[2],-split[m])
        else:
            blocks=ring.lists(a,(n-1)//m)
            h=before[:]
            for d in range(m,n):
                for j in range(1,1+d//m):
                    h[d]=ring.plus(h[d],ring.product(before[d-j*m],blocks[j]))
                assert ring.mass(h[d])==scalar[m][d]
            exact=ring.write([x-y for x,y in zip(ring.read(h[-1]),ring.read(before[-1]))])
        assert q%g==0
        hist=Ring(g).read(exact%(B**g-1))
        assert sum(hist)==ring.mass(exact)
        total+=sum(hist)
        largest=max(largest,max(hist))
        if n>=26:
            lines.append(f"{n} max branch through {m} subtotal {total}")
    a=[0]+[scalar[j-1][j-1] for j in range(1,n+1)]
    # Independent dissymmetry formula, without any reference to branch size.
    assert 2*total == 2*a[n]+(a[n//2] if n%2==0 else 0)-sum(a[j]*a[n-j] for j in range(1,n))
    return f"{n} marks {total} buckets {sum(groups)} max {largest}", lines


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    scalar=ordinary_series()
    computed=[]
    trace=[]
    for n in range(4,MAX+1):
        line,subtotals=audit(n,scalar)
        computed.append(line)
        trace.extend(subtotals)
        print(line,flush=True)
    assert computed==LOG.read_text("ascii").splitlines()
    print("PASS: total, groups and largest group for all orders 4 through 31")
    print("Independent branch subtotals")
    print("\n".join(trace))
