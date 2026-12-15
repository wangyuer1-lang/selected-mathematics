"""Small exact tests of the path determinant and the odd-dimensional lemma."""
from itertools import product, combinations
from collections import Counter
from math import prod

from phase_lattice import hnf, residual, index, signed_ball, length


def det(A):
    if not A:
        return 1
    return sum(((-1)**j)*v*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,v in enumerate(A[0]) if v)


def edges(v,rev=False):
    n = len(v)
    p = [0]*n
    order = list(range(n))
    if rev:
        order.reverse()
    for i in order:
        sign = 1 if v[i]>0 else -1
        for _ in range(abs(v[i])):
            if sign < 0:
                p[i] -= 1
            yield i,sign,tuple(p)
            if sign > 0:
                p[i] += 1


def path_test(A,rev):
    n = len(A)
    L = hnf(A)
    expected = 1 if det(A)>0 else -1
    total = Counter()
    for E in product(*(edges(r,rev) for r in A)):
        axes = [e[0] for e in E]
        if len(set(axes)) != n:
            continue
        parity = sum(i>j for i,j in combinations(axes,2))
        x = residual(tuple(map(sum,zip(*(e[2] for e in E)))),L)
        total[x] += (-1)**parity*prod(e[1] for e in E)
    if set(total.values()) != {expected} or len(total) != index(L):
        raise AssertionError((A,total,expected))


def power_two_test(A):
    n = len(A)
    L = hnf(A)
    zero = (0,)*n
    short = {residual(u,L) for u in signed_ball(n,n-1)}
    # Only groups of at most 3^3 elements occur here.
    box = [range(row[i]) for i,row in enumerate(L)]
    count = 0
    for x in product(*box):
        v = x
        for j in range(index(L).bit_length()+1):
            if v == zero:
                order = 1 << j
                count += 1
                if not any(residual(tuple(i*u for u in x),L) in short
                           for i in range(1,max(2,order),2)):
                    raise AssertionError(('odd multiple',A,x))
                break
            v = residual(tuple(2*z for z in v),L)
    return count


def main():
    runs = triples = tors = 0
    for n,bound in ((2,5),(3,3)):
        vectors = [row for row in signed_ball(n,bound)
                   if row>(0,)*n and (n==2 or length(row)==3)]
        for A in combinations(vectors,n):
            if not det(A):
                continue
            path_test(A,False)
            path_test(A,True)
            runs += 2
            if n==3:
                triples += 1
                tors += power_two_test(A)
    print('Signed path determinant checks',runs)
    print('Independent length-three triples',triples)
    print('Two-primary classes including zero, counted per triple',tors)


if __name__ == '__main__':
    main()
