"""Exact checks for the dimension-eight obstruction and pointwise collisions.
No external packages. Run with python -B checks/eight.py.
"""
import sys
sys.dont_write_bytecode = True
from itertools import permutations
from math import gcd
from pointcounts import require, resultant, rank_windows
from sharp import valid, multiply


# Sparse Z[u,a,t,w]. The four-by-four determinant is expanded directly.
zero = (0,0,0,0)


class Poly:
    def __init__(self, value):
        if isinstance(value, Poly):
            self.d = value.d
        elif isinstance(value, dict):
            self.d = {k:v for k,v in value.items() if v}
        else:
            self.d = {zero:value} if value else {}

    def __neg__(self):
        return Poly({k:-v for k,v in self.d.items()})

    def __add__(self, other):
        d = self.d.copy()
        for k,v in Poly(other).d.items():
            d[k] = d.get(k,0)+v
        return Poly(d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -Poly(other)

    def __rsub__(self, other):
        return Poly(other) - self

    def __mul__(self, other):
        d = {}
        for k,v in self.d.items():
            for j,s in Poly(other).d.items():
                r = tuple(a+b for a,b in zip(k,j))
                d[r] = d.get(r,0)+v*s
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        v = Poly(1)
        for _ in range(n):
            v = v * self
        return v


def obstruction():
    u,a,t,w = (Poly({tuple(int(k==j) for j in range(4)):1}) for k in range(4))
    b = t+a*(u-1)
    c = t*(u+1)-2*a
    d = u**2+(u**2-1)*b+c+t-a*(u**3+1)
    require(not ((u**2+1)*(d+a*(u**3+1)) - u**4-u**2-(u**4+1)*b-(u**2+u)*c).d,
            "third-order identity")
    f = [u**4,a*u**3,(b+w)*u**2,c*u,d-w*(u**2+1),c,b+w,a,Poly(1)]
    r = [sum(f[j::5]) for j in range(5)]
    A = [[r[(i-j)%5]-r[4-j] for j in range(4)] for i in range(4)]
    F = Poly(0)
    for pi in permutations(range(4)):
        odd = sum(pi[i]>pi[j] for i in range(4) for j in range(i+1,4))%2
        col = Poly(1-2*odd)
        for i,j in enumerate(pi):
            col *= A[i][j]
        F += col
    # (F(w)-F(-w))/(2w) keeps odd powers and lowers the w-exponent.
    V = {(i,j,k,l-1):v for (i,j,k,l),v in F.d.items() if l%2}
    require({z:v for z,v in V.items() if z[0]>=12} ==
            {(13,1,0,0):5,(12,0,1,0):-5}, "leading terms")
    require({z:v for z,v in V.items() if z[0] in (10,8) and not z[1] and not z[2]} ==
            {(10,0,0,2):5,(10,0,0,0):-5,(8,0,0,2):5,(8,0,0,0):5},
            "contradictory specialization")
    require(not rank_windows(8,7),"basic sufficient test actually fails")
    return dict(variables="u a t w",nonzero_terms=len(V),
                coefficients={"13":"5a","12":"-5t","10 at a=t=0":"5(w^2-1)","8 at a=t=0":"5(w^2+1)"})


def factor_union(m):
    # Union of order 1 through m roots. Used here for m <= 6.
    phi = [[-1,1],[1,1],[1,1,1],[1,0,1],[1,1,1,1,1],[1,-1,1]]
    out = [1]
    for f in phi[:m]:
        out = multiply(out,f)
    return out


def pointwise():
    res = []
    for m in range(1,7):
        r = factor_union(m)
        L = len(r)-1
        require(L==sum(sum(gcd(j,k)==1 for j in range(1,k+1)) for k in range(1,m+1)),"union size")
        g = 2*L
        for q in (5,25,125,625,3125,15625):
            # B=prod(X-zeta)(X-q/zeta). The set is closed under inversion.
            v = [r[i]*q**(L-i) for i in range(L+1)]
            D = [0]*(g-L)+multiply(r,v)+[0]*(g-L)
            polynomials = []
            for e in (-1,0,1):
                P = [x*e for x in D]
                P[0] = q**g
                P[-1] = 1
                P[g] += 2
                if gcd(q,P[g]) != 1 or not valid(P[g:][::-1],q):
                    break
                require(all(P[j]==P[2*g-j]*q**(g-j) for j in range(g)),"palindromic pairing")
                polynomials.append(P)
            if len(polynomials) < 3:
                continue
            for d in range(1,m+1):
                require(all(sum(D[i::d])==0 for i in range(d)),"pointwise evaluation")
                require(len({resultant(P,d) for P in polynomials})==1,"count recovery")
            require(len({tuple(P) for P in polynomials})==3,"distinct inputs")
            res.append(dict(first_equal=m,orders_union=L,g=g,q=q,ordinary_inputs=3,
                            middle_coefficients=" ".join(str(P[g]) for P in polynomials)))
            break
        else:
            raise ArithmeticError("could not certify example")
    return res


def run():
    return dict(obstruction=obstruction(),pointwise=pointwise())


if __name__ == "__main__":
    import json
    print(json.dumps(run(),indent=2))
