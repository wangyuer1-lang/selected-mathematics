"""Exact checks for power sums, using Python's standard library. No file writes.
The small fibres are certified over C by elimination in Q[T], not by a box search.
"""
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, permutations
from math import factorial, gcd, lcm, prod


def check(test,info):
    if not test:
        raise ArithmeticError(info)


def trim(f):
    f=list(f)
    while f and f[-1]==0:
        f.pop()
    return f


def norm(f):
    f=trim(f)
    if not f:
        return []
    t=lcm(*(v.denominator for v in f))
    t=t if f[-1]>0 else -t
    g=[int(t*v) for v in f]
    d=reduce(gcd,g)
    return [v//d for v in g]


def scale(f,c):
    return trim(a*c for a in f)


def add(*ps):
    out=[0]*max(map(len,ps))
    for f in ps:
        for i,x in enumerate(f):
            out[i]+=x
    return trim(out)


def mul(*ps):
    a=[1]
    for b in ps:
        if not a or not b:
            return []
        c=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j]+=x*y
        a=trim(c)
    return a


def power(f,k):
    return mul(*([f]*k))


def divide(f,g):
    a=trim(f)
    b=trim(g)
    check(b,'zero polynomial divisor')
    q=[0]*(max(0,len(a)-len(b)+1))
    while len(a)>=len(b):
        j=len(a)-len(b)
        z=Q(a[-1],b[-1])
        q[j]=z
        for i,x in enumerate(b):
            a[i+j]-=z*x
        a=trim(a)
    return trim(q),a


def poly_gcd(a,b):
    a,b=norm(a),norm(b)
    while b:
        a,b=b,norm(divide(a,b)[1])
    return a


def eval_at(f,z):
    return sum(x*z**i for i,x in enumerate(f))
