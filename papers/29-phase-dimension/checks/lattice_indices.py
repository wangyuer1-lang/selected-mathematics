"""Exact three-dimensional index search in row Hermite normal form.

Run without options for the table in Section 1. No symmetry reduction,
floating point arithmetic, precomputed lower bounds or external modules.
"""
from math import gcd
from itertools import combinations


def ball_size(r):
    return (4*r**3 + 6*r*r + 8*r + 3)//3


def minimum_volume(delta):
    r = (delta-1)//2
    return ball_size(r) + (delta % 2 == 0)*(2*r*r + 2*r + 1)


def factorizations(n, delta):
    # The vertical basis vector by itself has length c.
    for ab in range(1, n//delta + 1):
        if n % ab:
            continue
        for a in range(1, ab+1):
            if ab % a == 0:
                yield a, ab//a, n//ab


def cyclic_quotient(M):
    # The first two Smith factors have product the gcd of the 2x2 minors.
    (a,u,v), (_,b,w), (_,_,c) = M
    return gcd(a*b, a*w, u*w-v*b, a*c, u*c, b*c) == 1


def bad_vertical(c, coeff):
    # prefix[i] encodes all v in [0,c) with coeff*v mod c < i.
    rows = [0]*(c+1)
    for v in range(c):
        rows[(coeff*v) % c + 1] |= 1 << v
    for i in range(c):
        rows[i+1] |= rows[i]
    return rows


def forbidden(prefix, center, radius):
    c = len(prefix)-1
    if 2*radius+1 >= c:
        return prefix[c]
    lo = (center-radius) % c
    hi = (center+radius) % c
    if lo <= hi:
        return prefix[hi+1] ^ prefix[lo]
    return prefix[hi+1] | (prefix[c] ^ prefix[lo])


def admissible(delta, n):
    # Row basis (a,u,v), (0,b,w), (0,0,c), with 0<=u<b and 0<=v,w<c.
    # First check vectors with first coordinate zero. Then remove every
    # v giving a vector of length <= delta-1 with positive first coordinate.
    K = delta-1
    count, scanned, first, cyclic = 0, 0, None, 0
    for a, b, c in factorizations(n, delta):
        scanned += b*c*c
        good_w = []
        for w in range(c):
            if all(min((w*y) % c, (-w*y) % c) > K-b*y
                   for y in range(1, K//b + 1)):
                good_w.append(w)
        if not good_w:
            continue
        pref = [None] + [bad_vertical(c, t) for t in range(1, K//a + 1)]
        for u in range(b):
            rows = []
            for t in range(1, K//a + 1):
                slack = K-t*a
                for y in range(-((slack+t*u)//b), (slack-t*u)//b + 1):
                    rows.append((pref[t], y, slack-abs(t*u+y*b)))
            rows.sort(key=lambda z: -z[2])
            for w in good_w:
                mask = (1 << c)-1
                for f, y, r in rows:
                    mask &= ~forbidden(f, -y*w, r)
                    if not mask:
                        break
                if mask:
                    count += mask.bit_count()
                    while mask:
                        v = (mask & -mask).bit_length()-1
                        mask &= mask-1
                        basis = ((a,u,v), (0,b,w), (0,0,c))
                        independent_check(delta, basis)
                        short_basis(delta, basis)
                        cyclic += int(cyclic_quotient(basis))
                        if first is None:
                            first = basis
    return count, scanned, first, cyclic


def independent_check(delta, basis):
    (a, u, v), (_, b, w), (_, _, c) = basis
    K = delta-1
    # Test membership of every nonzero short vector, directly.
    for x in range(0, K+1):
        if x % a:
            continue
        p = x//a
        for y in range(-(K-x), K-x+1):
            if (y-p*u) % b:
                continue
            q = (y-p*u)//b
            for z in range(-(K-x-abs(y)), K-x-abs(y)+1):
                if x == y == z == 0:
                    continue
                if (z-p*v-q*w) % c == 0:
                    raise AssertionError((delta, basis, (x,y,z)))


def short_basis(delta, M):
    """Check Section 9's short basis condition by lattice membership."""
    (a,u,v), (_,b,w), (_,_,c) = M
    rows = []
    for x in range(0,delta+1,a):
        i = x//a
        for y in range(-delta+x,delta-x+1):
            if (y-u*i) % b:
                continue
            j = (y-u*i)//b
            for z in {delta-x-abs(y), -delta+x+abs(y)}:
                if (x,y,z) > (0,0,0) and (z-i*v-j*w) % c == 0:
                    rows.append((x,y,z))
    for triple in combinations(rows,3):
        (p,q,r), (h,k,l), (d,e,f) = triple
        det = p*(k*f-l*e)-q*(h*f-l*d)+r*(h*e-k*d)
        if abs(det) != a*b*c:
            continue
        if all(min(sum(abs(t+sign*s) for t,s in zip(U,V))
                   for sign in (1,-1)) <= delta+delta%2
               for U,V in combinations(triple,2)):
            return triple
    raise AssertionError(('no short basis', delta, M, rows))


def solve(delta, upper):
    tested = 0
    for n in range(minimum_volume(delta), upper+1):
        cnt, scanned, first, cyclic = admissible(delta, n)
        tested += scanned
        if cnt:
            return n, cnt, tested, first, cyclic
    raise AssertionError(('no admissible lattice',delta,upper))


def main():
    print('delta   min_index  minimizing_HNFs  cyclic  eligible_HNFs  first_row_basis')
    for delta, upper in enumerate((27,38,70,92,144,178,260,304,421,486,635),5):
        n, cnt, tested, first, cyclic = solve(delta, upper)
        print('%5d %11d %16d %7d %14d  %s' % (delta,n,cnt,cyclic,tested,first),flush=True)
        if n != upper:
            raise AssertionError(('found a smaller lattice',delta,n))

    print('Short basis verified on every minimizing HNF above.')


if __name__ == '__main__':
    main()
