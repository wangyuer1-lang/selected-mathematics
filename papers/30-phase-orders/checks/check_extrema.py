"""Reconstruct finite ambient groups from selected extremal subgroups.

Use exact triangular solves to build a concrete list of frequencies.
Only the generating rows use the constructions of Section 8. The
computed orders use the general support algorithm, including splitting.
"""
from math import lcm
from fractions import Fraction

from check_supports import bounds, check
from phase_lattice import PhaseModel, hnf, unit


def as_support(n,t,rows):
    N = n+t
    B = hnf(list(rows)+[unit(N,i,2) for i in range(n,N)])
    check(len(B)==N)
    lifts = []
    for i in range(N):
        x = [Fraction(0)]*N
        for j in range(N):
            x[j] = (int(i==j)-sum(x[u]*B[u][j] for u in range(j)))/Fraction(B[j][j])
        lifts.append(x)
    D = lcm(*(z.denominator for row in lifts for z in row))
    check(D>1)
    points = [tuple(int(z*D) for z in row) for row in lifts]
    M = PhaseModel([D]*N,points[:n],points[n:])
    check(M.full==B)
    return M


def block(m,t,p):
    N = m+t
    h = p//2
    bits = (1,)*t
    if p%2==0 or m==1:
        cols = [unit(N,i,2*h) for i in range(m)]
        w = (h,)*m+bits
    elif p==3 and not t:
        cols = [unit(N,i,3) for i in range(m)]
        w = (1,)*m
    else:
        cols = []
        end = m//2*2 if p==3 else 2
        for j in range(0,end,2):
            cols.append(tuple(2*h*int(i==j)+int(i==j+1) for i in range(N)))
            cols.append(unit(N,j+1,p))
        cols.extend(unit(N,j,3 if p==3 else 2*h) for j in range(end,m))
        w = (h,h+1)*(end//2)+(0 if p==3 else h,)*(m-end)+bits
    return cols+[w]


def build(n,t,p,mode):
    N = n+t
    o,g,u = bounds(n,t,p)
    if n==0:
        return [(1,)*t] if t>=3 else []
    if n==1:
        if o==p:
            return [unit(N,0,p)]
        elif p%2:
            return [unit(N,0,p),(0,)+(1,)*t]
        else:
            return [(p//2,)+(1,)*t]
    if mode==0 and o>p:
        return block(n,t,p)
    if mode==1 and g>2*p:
        return block(n,t,p)
    if mode==2 and u>2*p:
        if n==2 and p==3:
            return [(2,-1)+(0,)*t,(0,3)+(0,)*t,(1,1)+(1,)*t]
        return [unit(N,0,p)]+[(0,)+v for v in block(n-1,t,p)]
    return [unit(N,i,p) for i in range(n)]


def threshold(M,p,mode,target):
    # Increasing data, so only the two orders bracketing each threshold
    # are needed. Earlier orders are excluded by monotonicity.
    M.relations(target)
    check(M.profile(p,False)['dimension']==0)
    if p>2:
        check(M.profile(p-1,False)['dimension']>0)
    field = ('oriented','generic','uniform')[mode]
    check(M.profile(target,mode==2)[field],p,mode,target)
    if target>2:
        check(not M.profile(target-1,mode==2)[field],p,mode,target-1)


def main():
    cases = [(0,t,2) for t in range(1,7)]
    cases += [(n,t,p) for n in range(1,6) for t in range(7-n) for p in range(3,7)
              if n<=3 or p<=4]
    cases += [(5,2,3),(4,3,3),(2,5,5)]
    for n,t,p in cases:
        for mode,target in enumerate(bounds(n,t,p)):
            M = as_support(n,t,build(n,t,p,mode))
            threshold(M,p,mode,target)
    print('Parameter triples',len(cases))
    print('Thresholds verified on attaining constructions',3*len(cases))


if __name__ == '__main__':
    main()
