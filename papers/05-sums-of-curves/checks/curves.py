"""Exact checks for a mixed additive and multiplicative experiment."""
from itertools import combinations, permutations
from math import gcd, prod
import sys
sys.dont_write_bytecode = True
from powersums import add, scale, mul, poly_gcd, check, trim, eval_at


def det_poly(rows):
    """Determinant in Z[S] for the 5 by 5 Sylvester matrix below."""
    n = len(rows)
    out = []
    for pi in permutations(range(n)):
        inv = sum(pi[i]>pi[j] for i in range(n) for j in range(i+1,n))
        out = add(out,scale(mul(*(rows[k][pi[k]] for k in range(n))),(-1)**inv))
    return out


def BC(B,C):
    # Eliminate D=xy, leaving S=x+y. B polynomial is monic in D.
    u = [[1],[],[0,3],[1-B,0,0,-1]]
    v = [[0,5],[0,0,0,-5],[-C,0,0,0,0,1]]
    rows = [[[]]*i+u+[[]]*(1-i) for i in range(2)]
    rows += [[[]]*i+v+[[]]*(2-i) for i in range(3)]
    return det_poly(rows)


def two(A,B,C):
    # 8*(1-S^3+3SD+D^3-B) and 4*(S^5-5DS^3+5D^2S-C) for D=(S^2-A)/2
    return [8*(1-B)-A**3,-12*A,3*A*A,4,-3*A,0,1],[-4*C,5*A*A,0,0,0,-1]


def mixed():
    cards = (13,182,275)
    result = []
    for A,B,C in permutations(cards):
        AB,AC = two(A,B,C)
        f = poly_gcd(AB,AC)
        check(f==([-5,1] if (A,B,C)==cards else [1]),"mixed assignment")
        for x in range(1,4):
            for y in range(2,5):
                if x*x+y*y != A:
                    continue
                check(eval_at(AB,x+y)==8*((1-x**3)*(1-y**3)-B),"AB identity")
                check(eval_at(AC,x+y)==4*(x**5+y**5-C),"AC identity")
        result.append(dict(A=A,B=B,C=C,common_polynomial="S-5" if len(f)==2 else "1",count=len(f)-1))
    ab,ac=two(*cards)
    bc=BC(*cards[1:])
    for f,count in ((ab,6),(ac,5),(bc,15)):
        check(len(f)==count+1 and eval_at(f,5)==0,"degree or true pair")
        check(poly_gcd(f,[k*f[k] for k in range(1,len(f))])==[1],"squarefree")
    return dict(assignments=result, pair_counts={"AB":6,"AC":5,"BC":15}, BC_ascending=bc)


def interval_design():
    counts = []
    primes = [2,3,5,7,11,13,17,19,23,29,31,37]
    for n in range(1,8):
        for t in range(4):
            r = n+t+1
            cases = 0
            for missing in combinations(range(r), t):
                S=[set(range(j,j+t+2))-set(missing) for j in range(n)]
                for j in range(n):
                    check(gcd(*(primes[i] for i in S[j]))==1,"gcd")
                for k in range(1,n+1):
                    for J in combinations(range(n),k):
                        check(len(set.union(*(S[j] for j in J)))>=k+1,"strict Hall")
                        cases += 1
            counts.append(dict(n=n, t=t, rows=r, incidences=n*(t+2), tests=cases))
    return counts


def run():
    return dict(mixed=mixed(), interval_design=interval_design())


if __name__=="__main__":
    import json
    print(json.dumps(run(),indent=2))
