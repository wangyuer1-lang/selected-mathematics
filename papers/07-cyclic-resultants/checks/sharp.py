"""Recover a promised integral polynomial from its first g cyclic resultants.
Examples
    python -B checks/sharp.py
    python -B checks/sharp.py 271 73984 5473632256
The numerical stage uses guard digits and a fast truncation. An answer is
accepted only after exact root-condition and integer-resultant checks.
The manuscript gives separate, deliberately conservative worst-case bit bounds.
"""
import sys
sys.dont_write_bytecode = True
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import gcd, isqrt, comb
from functools import reduce
import json
from pointcounts import resultant, trace, require, determinant


def positive_semidefinite(A):
    """Symmetric integer Schur complements. Preserve signs on rescaling."""
    A = [row[:] for row in A]
    while A:
        a = A[0][0]
        if a < 0 or (not a and any(A[0])):
            return False
        if not a:
            A = [r[1:] for r in A[1:]]
            continue
        A = [[a * A[i][j] - A[i][0] * A[0][j]
              for j in range(1, len(A))] for i in range(1, len(A))]
        d = reduce(gcd, (x for row in A for x in row), 0)
        if d > 1:
            A = [[x // d for x in row] for row in A]
    return True


def valid(a, q):
    """Test all trace roots in the closed interval [-2 sqrt(q), 2 sqrt(q)].
    The first trace form excludes nonreal roots by interpolation, the
    second excludes out-of-range real roots. Repeated roots are allowed.
    """
    if len(a) < 2 or a[0] != 1:
        return False
    g = len(a) - 1
    t = trace(a, q)[::-1]
    s = [g]
    for m in range(1, 2*g + 1):
        v = -sum(t[i] * s[m-i] for i in range(1, min(m, g+1)))
        s.append(v - (m*t[m] if m <= g else 0))
    H = [[s[i+j] for i in range(g)] for j in range(g)]
    G = [[4*q*s[i+j] - s[i+j+2] for i in range(g)] for j in range(g)]
    return positive_semidefinite(H) and positive_semidefinite(G)


def full_polynomial(q, a):
    g = len(a) - 1
    return [a[j]*q**(g-j) for j in range(g)] + a[::-1]


def verify_candidate(q, pairs, a):
    if a[0] != 1 or len(a) != len(pairs) + 1:
        return False
    f = full_polynomial(q, a)
    if any(resultant(f, m) != v for m, v in enumerate(pairs, 1)):
        return False
    return valid(a, q)


def mobius(n):
    out = [0, 1] + [0] * (n-1)
    for i in range(1, n+1):
        for j in range(2*i, n+1, i):
            out[j] -= out[i]
    return out


def estimate(q, pairs, digits, M, max_steps):
    g = len(pairs)
    with localcontext() as ctx:
        ctx.prec = digits
        root = D(q).sqrt()
        s = 1 / root
        mu = mobius(g)
        logq = D(q).ln()
        obs = [D(0)] + [(D(v).ln() - g*m*logq)/m for m, v in enumerate(pairs, 1)]
        y = [D(0)]
        kernel = [[] for _ in range(g+1)]
        for i in range(1, g+1):
            step = g // i
            y.append(root**i * sum(mu[k]*obs[i*k] for k in range(1, step+1)))
            for ell in range((step+1)*i, M+1, i):
                coeff = sum(mu[k] for k in range(1, step+1) if ell % (k*i) == 0)
                if coeff:
                    kernel[i].append((ell, coeff*s**(ell-i)))
        x = y[:]
        for iteration in range(max_steps+1):
            L = [D(1)]
            for j in range(1, g+1):
                L.append(sum(k*x[k]*L[j-k] for k in range(1, j+1))/j)
            a = [int((r*root**j).to_integral_value()) for j,r in enumerate(L)]
            if verify_candidate(q, pairs, a):
                return dict(q=q, g=g, a0_to_ag=a, updates=iteration,
                            precision_digits=digits, series_end=M,
                            exact_checks="all counts and both trace forms")
            L += L[-2::-1]
            f = x[:]
            for n in range(g+1, M+1):
                t = n*L[n] if n <= 2*g else D(0)
                f.append((t - sum(k*f[k]*L[n-k] for k in range(max(1,n-2*g),n)))/n)
            nx = [D(0)] + [y[i] - sum(f[ell]*coef for ell,coef in kernel[i])
                          for i in range(1, g+1)]
            if x == nx:
                break
            x = nx
    return None


def recover(q, counts):
    if not isinstance(q, int) or q < 271 or not counts or any(
            not isinstance(u, int) or u <= 0 for u in counts):
        raise ValueError("need integer q >= 271 and g positive integer counts")
    pairs = sorted(counts)
    g = len(pairs)
    for m,v in enumerate(pairs,1):
        # A loose rational interval catches mistyped or impossible inputs.
        limit = isqrt(q**m)
        if not (limit-1)**(2*g) <= v <= (limit+2)**(2*g):
            raise ValueError("outside the Weil bounds")
    for factor in (1, 2, 4):
        digits = factor * (40 + g*(len(str(q))+2))
        M = factor * (4*g+16)
        ans = estimate(q,pairs,digits,M,factor*(20+2*g))
        if ans is not None:
            return ans
    raise ArithmeticError("no exact certificate at the trial precisions; check the input or increase precision")


def multiply(u,v):
    z = [0] * (len(u)+len(v)-1)
    for j,x in enumerate(u):
        for i,y in enumerate(v):
            z[i+j] += x*y
    return z


def roundtrip():
    cases = []
    for q,g,kind in [(271,1,"constant trace"),(271,2,"constant trace"),
                     (271,3,"uniform"),(271,5,"cluster"),(271,8,"spread"),
                     (271,12,"cluster"),(271,16,"cluster"),(271,24,"cluster"),
                     (289,8,"endpoints"),(289,17,"endpoint"),
                     (1024,13,"endpoint"),(65537,9,"spread")]:
        lim = isqrt(4*q)
        if kind == "uniform":
            f = [q**g]+[0]*(2*g-1)+[1]
        else:
            f = [1]
            for i in range(g):
                b = {"constant trace":0, "cluster":-lim, "endpoint":-lim,
                     "endpoints":(-1)**i*lim, "spread":-lim+2*lim*i//(g-1 or 1)}[kind]
                f = multiply(f,[q,-b,1])
        data = [resultant(f,m) for m in range(1,g+1)]
        ans = recover(q, data[::-1])
        require(f == full_polynomial(q,ans['a0_to_ag']), ("recovery",q,g,kind))
        cases.append(dict(q=q,g=g,locations=kind,updates=ans["updates"],
                          digits=ans["precision_digits"],series_end=ans["series_end"],
                          largest_count_digits=len(str(max(data))),exact_match=True))
    return cases


def rational_example():
    out = []
    for f,d in [([27,45,45,30,15,5,1],1),
                ([27*91,4005,45*91,2830,15*91,445,91],91)]:
        out.append([F(resultant(f,m),d**m) for m in range(1,5)])
    require(out[0][:3] == out[1][:3] == [168,1344,14112],"rational equality")
    require([r[3] for r in out] == [559104,F(529324032,1183)],"fourth count")
    points = [F(-17,5),-3,-1,0]
    require(all(t*t < 12 and (2*(i%2)-1)*(91*t**3+445*t*t+546*t+160)>0
                for i,t in enumerate(points)),"three interior roots")
    return [[str(x) for x in r] for r in out]


def sign_from_intervals(rows, bits):
    """Gaussian elimination with outward integer rounding on a common dyadic grid.
    Input rows are pairs (integer numerators, positive denominator).
    Return 0 only when this precision does not certify a sign.
    """
    scale = 1 << bits
    A = [[(scale*x//d, -((-scale*x)//d)) for x in row] for row,d in rows]
    n = len(A)
    sign = 1
    for k in range(n):
        def margin(i):
            a,b = A[i][k]
            return max(a, -b)
        j = max(range(k,n), key=margin)
        if margin(j) <= 0:
            return 0
        if j != k:
            A[k], A[j] = A[j], A[k]
            sign = -sign
        lo,hi = A[k][k]
        if hi < 0:
            sign = -sign
        for i in range(k+1,n):
            n0,n1 = A[i][k]
            small = min(a*scale//b for a in (n0,n1) for b in (lo,hi))
            large = max(-((-a*scale)//b) for a in (n0,n1) for b in (lo,hi))
            for j in range(k+1,n):
                l,u = A[k][j]
                vals = (small*l,small*u,large*l,large*u)
                p,r = A[i][j]
                A[i][j] = (p+((-max(vals))//scale),r-min(vals)//scale)
    return sign


def jacobian_sign(g, reciprocal_s, minus):
    """Confluent evaluation at -1 or +1, a finite integer calculation.
    Drop positive row and column factors. Finite differences sum the series
    sum_{d>=1} z^(d-1) binom(dm+j,2j+1), z=(+/- 1 / reciprocal_s)^m.
    """
    A = []
    for m in range(1,g+1):
        a, b = ((-1)**m if minus else 1), reciprocal_s**m
        row = []
        for j in range(g):
            v = [comb(d*m+j, 2*j+1) for d in range(1,2*j+3)]
            s = 0
            for k in range(2*j+2):
                s += v[0]*a**k*(b-a)**(2*g-1-k)
                v = [r-l for l,r in zip(v,v[1:])]
            row.append((-s if minus and (m-1-j)%2 else s))
        A.append((row,(b-a)**(2*g-1)))
    result = sign_from_intervals(A, 12*g+64)
    if g <= 9:
        v = determinant([row for row,d in A])
        require(result == (v>0)-(v<0),"interval vs exact determinant")
    return result


def bounds():
    # sqrt(10) bracket. Critical q solves 729 q^2 - 197458 q + 729 = 0.
    def f(q):
        return 729*q*q - 197458*q + 729
    require(f(F(27085776207,10**8)) < 0 < f(F(27085776208,10**8)), "critical q")
    require(31622776**2 < 10*10**14 < 31622777**2, "sqrt(10)")
    r,t = F(31622776,10**7),F(31622777,10**7)
    v,w = (7-2*r)/3,(13-4*r)/3
    lam = w/((7-2*t)/3)
    require(F(116,1000)<(13-4*t)/3<w<F(117,1000) and F(225,1000)<(7-2*t)/3<v<F(226,1000)
            and w*v<F(27,1000) and lam<F(52,100),"radii")
    S = F(27,973)+F(52,48)
    R = 4*F(12,100)**3
    V,W = F(226,1000),F(12,100)
    u = R*F(52,48)
    A = (1+V**2)*(2*R)/(1-2*R)
    T = (1+W**2)*F(112,88)**4*u/(1-u)
    B = T/(1-T)
    L = F(541,1000)+F(459,1000)*F(611,1000)
    require(F(884,1000)**4<F(611,1000) and 2*F(52,100)**2<F(541,1000),"max atoms")
    require(S<F(1112,1000) and L<F(822,1000) and L*S<F(92,100),"contraction")
    require(A<F(15,1000) and T<F(21,1000) and B<F(22,1000),"nearby")
    require(F(1112,1000)*(F(822,1000)+F(15,1000)+F(22,1000)+F(15*22,10**6))<F(96,100),"iteration")
    require(5*F(4,17)**2+6*F(4,17)-1-F(44,64)>0,"three-dimensional sign")
    return dict(q_star="270.85776207 < q* < 270.85776208",valid_norm="<0.92",ball_norm="<0.96")


def run():
    require(valid([1,0,2*271],271) and not valid([1,0,2*271+1],271),"nonreal trace roots")
    require(valid([1,34],289) and not valid([1,35],289),"Weil endpoint")
    examples = []
    for g,Q in [(3,3),(5,7),(7,8),(9,9),(13,10),(15,11),(21,12),(29,13),(41,14),(9,17)]:
        lo,hi = jacobian_sign(g,Q,True),jacobian_sign(g,Q,False)
        require(hi==1 and (lo==-1 if Q<17 else lo==1),("finite orientation",g,Q,lo,hi))
        examples.append(dict(g=g,q=Q*Q,left_sign=lo,right_sign=hi))
    return dict(threshold=bounds(),rational_pair=rational_example(),orientation=examples,recovery=roundtrip())


if __name__ == "__main__":
    result = run() if len(sys.argv)==1 else recover(int(sys.argv[1]),[int(x) for x in sys.argv[2:]])
    print(json.dumps(result, indent=2))
