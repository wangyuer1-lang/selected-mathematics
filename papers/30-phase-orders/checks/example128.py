"""Exact verification of the 128-point example. Independent of phase_lattice."""
from itertools import combinations_with_replacement, product

G = [x for x in product(range(4),repeat=4) if sum(x[:3])%2 == 0]


def plus(x,y,s=1):
    return tuple((a+s*b)%4 for a,b in zip(x,y))


def signal(x,e):
    a,b,c,d = x
    return 13+2*((1,e,-1,-e)[a]+(1,0,-1,0)[b]+(1,0,-1,0)[c]+(2,-1,-2,1)[d])


def times(z,w):
    a,b = z
    c,d = w
    return a*c-b*d,a*d+b*c


def multiset_checks():
    # Fourier indices are 0 and the signed coordinates 1,...,4.
    # Relations modulo 4 are 0000 and 2220.
    rows = []
    coeff = []
    for s in (1,-1):
        coeff.append({0:(13,0),1:(1,-s),-1:(1,s),2:(1,0),-2:(1,0),
                      3:(1,0),-3:(1,0),4:(2,1),-4:(2,-1)})
    for k in range(1,11):
        cnt = zero = dif = oriented = 0
        for word in combinations_with_replacement(range(-4,5),k):
            cnt += 1
            v = tuple((word.count(j)-word.count(-j))%4 for j in range(1,5))
            if v not in ((0,0,0,0),(2,2,2,0)):
                continue
            zero += 1
            p = []
            for z in coeff:
                t = (1,0)
                for a in word:
                    t = times(t,z[a])
                p.append(t)
            dif += p[0][0] != p[1][0]
            oriented += p[0] != p[1]
        rows.append((k,cnt,zero,oriented,dif))
    return rows


def main():
    F = [{x:signal(x,s) for x in G} for s in (1,-1)]
    values = [sorted(h.values()) for h in F]
    if len(G) != 128 or min(values[0]) != 3 or max(values[0]) != 23 or values[0] != values[1]:
        raise AssertionError('incorrect signal or histogram')
    if any(all(F[0][x] == F[1][plus(y,x,s)] for x in G) for s in (1,-1) for y in G):
        raise AssertionError('equivalent signals')
    rows = multiset_checks()
    print('k / multisets / zero sums / oriented discrepancies / averaged discrepancies')
    for row in rows:
        print(*row)
    if any(r[-1] for r in rows[:-1]) or not rows[-1][-1]:
        raise AssertionError('averaged data')
    if any(r[-2] for r in rows[:5]) or not rows[5][-2]:
        raise AssertionError('oriented data')
    direction = (1,0,1,1)
    vals = [sum(H[x]**8*H[plus(x,direction,s)]**2 for x in G for s in (-1,1)) for H in F]
    expected = [1030660096659,1030665257619]
    if vals != [256*z for z in expected]:
        raise AssertionError(('spatial check',vals))
    print('Tenth-order spatial averages:',*expected,'difference',expected[1]-expected[0])
    print('Distinct under all 256 translations and reflected translations.')


if __name__ == '__main__':
    main()
