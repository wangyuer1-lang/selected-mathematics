"""Exact binary example, m=3, b=2. No complex floating-point arithmetic.

Each of the two parity blocks is parametrized by (a,b,t) in C4 x C4 x C2
via (a,b,2t-a-b). Labels are 0,...,7 under XOR. Gaussian DFT, shortest
Fourier discrepancies and spatial counts do not use the lattice solver.
"""
from itertools import product
from math import prod

MOD = (4,4,2)*2+(2,2,2)
N = prod(MOD)
BITS = (0,1,2,3,4,5)
SIGN = tuple(product((1,-1),repeat=2))
DOMAIN = tuple(product(*(range(d) for d in MOD)))
K = tuple(x for x in product(range(4),repeat=3) if sum(x)%2==0)
FULL = tuple(a+b for a in K for b in K)


def check(ok,*values):
    if not ok:
        raise AssertionError(values)


def raw(p):
    a,b,t,c,d,u,h,j,k = p
    return (a,b,(2*t-a-b)%4,c,d,(2*u-c-d)%4), h+2*j+4*k


def sigma(sign,i):
    return sign[i//3] if i%3 == 0 else 1


def indicator(x,h,sign):
    return int(h in BITS and x[h] in (0,sigma(sign,h)%4))


def dft(sign):
    table = {p:(indicator(*raw(p),sign),0) for p in DOMAIN}
    for j,d in enumerate(MOD):
        nxt = {}
        for k in DOMAIN:
            re = im = 0
            for z in range(d):
                a,b = table[k[:j]+(z,)+k[j+1:]]
                c = (z*k[j]*(4//d))%4
                x,y = ((a,b),(b,-a),(-a,-b),(-b,a))[c]
                re += x
                im += y
            nxt[k] = re,im
        table = nxt
    return {p:z for p,z in table.items() if z != (0,0)}


def phase(z):
    a,b = z
    check(not a or not b or abs(a)==abs(b),z)
    v = max(abs(a),abs(b))
    return ((1,0),(1,1),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)).index((a//v,b//v))


def square(z):
    a,b = z
    return a*a+b*b


def compact(p):
    a,b,t,c,d,u,h,j,k = p
    return a+4*b+16*t,c+4*d+16*u,h+2*j+4*k


def add_block(i,j):
    return ((i+j)&3) + (((i&12)+(j&12))&12) + ((i^j)&16)


def order_search(left,right):
    # For a word, retain its frequency, the first phase p mod 4, and
    # half the phase difference d mod 4. Unit of phase is pi/4.
    # The two real parts agree exactly when d=0 or p+d=0 mod 4.
    check(set(left)==set(right),'support')
    steps = []
    for r in left:
        a,b = left[r],right[r]
        check(square(a)==square(b),a,b)
        diff = (phase(b)-phase(a))%8
        check(diff%2==0,diff)
        steps.append(compact(r)+(phase(a)%4,diff//2))
    add = [[add_block(i,j) for j in range(32)] for i in range(32)]
    seen = {(0,0,0,0,0)}
    layer = set(seen)
    orders = [None,None]
    for k in range(1,13):
        fresh = set()
        for a,b,h,p,d in layer:
            row,col = add[a],add[b]
            for i,j,z,q,e in steps:
                w = (row[i],col[j],h^z,(p+q)&3,(d+e)&3)
                if w not in seen:
                    fresh.add(w)
        for a,b,h,p,d in fresh:
            if a==b==h==0 and d:
                if orders[0] is None:
                    orders[0] = k
                if (p+d)%4 and orders[1] is None:
                    orders[1] = k
        layer = fresh
        seen.update(fresh)
    return orders,len(seen)


def offsets(both):
    out = []
    for i in range(6 if both else 3):
        j = (i//3)*3+(i+1)%3
        out.extend([((0,)*6,i),(tuple(int(k in (i,j)) for k in range(6)),i)])
    check(len(set(out))==len(out) and all(u in FULL for u,h in out),'offsets')
    return out


def count(sign,words,direction):
    total = [0]*8
    for x in FULL:
        for h in range(8):
            for u,j in words:
                k = h^j
                if k>=6 or (x[k]+direction*u[k])%4 not in (0,sigma(sign,k)%4):
                    break
            else:
                total[h] += 1
    return total


def all_subsets(s,words,direction):
    # Count exact hit masks on all positions, then sum over supersets.
    counts = [0]*(1<<len(words))
    for x in FULL:
        for h in range(8):
            mask = 0
            for i,(u,j) in enumerate(words):
                k = h^j
                if k<6 and (x[k]+direction*u[k])%4 in (0,sigma(s,k)%4):
                    mask |= 1<<i
            counts[mask] += 1
    for j in range(len(words)):
        bit = 1<<j
        for i in range(len(counts)):
            if not i&bit:
                counts[i] += counts[i|bit]
    return counts


def basis_check(support):
    from phase_lattice import PhaseModel, circuits, hnf, index
    # Read ordinary axes and signs directly from the transform.
    axes = [(1,0,0),(0,1,0),(3,3,1)]
    pairs = []
    for block in (0,1):
        for a in axes:
            for h in range(8):
                p = (0,)*3*block+a+(0,)*3*(1-block)+tuple(h>>j&1 for j in range(3))
                pairs.append(p)
    signs = [r for r in support if any(r) and all(2*x%d==0 for x,d in zip(r,MOD))]
    check(set(pairs).issubset(support) and 1+2*len(pairs)+len(signs)==len(support))
    M = PhaseModel(MOD,pairs,signs)
    def word(*terms):
        x = [0]*M.m
        for i,s in terms:
            x[i] += s
        return tuple(x)
    rows = [word((i,4)) for i in range(48)]
    for i in range(6):
        for h in range(1,8):
            a = 8*i+h
            rows.append(word((a,2),(8*i,-2)))
            rows.append(word((a,1),(8*i,-1),(h,-1),(0,1)))
    for j,p in enumerate(signs):
        h = compact(p)[-1]
        rows.append(word((48+j,1),(h,-1),(0,1)))
    for h,z in product(range(8),repeat=2):
        rows.append(word((h,1),(z,1),(h^z,-1),(0,-1)))
    rows = [r for r in rows if any(r)]
    for x in rows:
        check(sum(map(abs,x))<=4 and all(sum(u*v for u,v in zip(x,col))%d==0
              for col,d in zip(zip(*M.generators),MOD)),x)
    rank,c = circuits([r[:48] for r in rows])
    short = hnf(tuple(rows)+M.even)
    w = [word(*[(8*(3*j+i),2) for i in range(3)]) for j in range(2)]
    check(M.order==N and rank==48 and c==1)
    check(index(short)==4*M.order and hnf(short+tuple(w))==M.full)
    print('Fourier support / ordinary pairs / involutions',len(support),M.n,M.t)
    print('Certified rank / components / index at four',rank,c,index(short)//M.order)


def main():
    spectra = {s:dft(s) for s in SIGN}
    ref = spectra[(1,1)]
    print('Group size / number of ones',N,ref[(0,)*9][0])
    check(N==8192 and ref[(0,)*9]==(3072,0))
    for s in SIGN:
        check(set(spectra[s])==set(ref))
        for key,z in ref.items():
            other = spectra[s][key]
            check(square(z)==square(other))
            if s==(-1,-1):
                # Reverse both blocks about (0,1,1), i.e. parameter (0,1,1).
                # Nonfirst signs stay positive because of this translation.
                r = (key[1]+2*key[2]+key[4]+2*key[5])%4
                a,b = z[0],-z[1]
                check(other==((a,b),(b,-a),(-a,-b),(-b,a))[r],key,other,z)
    orders,n = order_search(ref,spectra[(-1,1)])
    check(orders==[6,12],orders)
    print('Shortest oriented / averaged Fourier discrepancies',*orders)
    print('Distinct reachable frequency-phase states through twelve',n)
    one,two = offsets(False),offsets(True)
    baseline = None
    for s in SIGN:
        a = count(s,one,1)
        u,v = [count(s,two,t) for t in (1,-1)]
        check(a[0]==32*int(s[0]==1) and u[0]==int(s==(1,1)) and v[0]==int(s==(-1,-1)),s,a,u,v)
        if baseline is None:
            baseline = (a[1:],u[1:],v[1:])
        check((a[1:],u[1:],v[1:])==baseline, s,a,u,v)
        print('Signs',*s,'six forward / twelve forward / twelve reverse',sum(a),sum(u),sum(v))
    tables = [all_subsets(s,two,d) for s in ((1,1),(-1,1)) for d in (1,-1)]
    differences = [a+b-c-d for a,b,c,d in zip(*tables)]
    check(differences==[0]*4095+[1])
    print('All 4095 proper subsets of the twelve offsets agree after averaging.')
    basis_check(ref)
    print('Averaged difference with twelve distinct offsets: 1/16384')


if __name__ == '__main__':
    main()
