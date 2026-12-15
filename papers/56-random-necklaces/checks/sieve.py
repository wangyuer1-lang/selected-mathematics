"""Small split primes for the averaged collision argument, all exact integers.
Prime ideals at split primes are counted as pairs (p, primitive d-th root mod p).
"""
from itertools import product
from collections import Counter
from functools import lru_cache
from math import gcd, prod, isqrt
from pointcounts import determinant, require


def divmod_poly(a,b):
    require(b[-1]==1,"monic")
    r=list(a)
    q=[0]*max(0,len(a)-len(b)+1)
    while len(r)>=len(b):
        j=len(r)-len(b)
        q[j]=r[-1]
        for i,v in enumerate(b):
            r[j+i]-=q[j]*v
        r.pop()
    return tuple(q),r+[0]*(len(b)-1-len(r))


@lru_cache(None)
def cyclo(d):
    f=(-1,)+(0,)*(d-1)+(1,)
    for h in range(1,d):
        if d%h==0:
            f,rem=divmod_poly(f,cyclo(h))
            require(not any(rem),"cyclotomic division")
    return f


def norm(a,d):
    phi=cyclo(d)
    return abs(determinant([divmod_poly((0,)*j+a,phi)[1] for j in range(len(phi)-1)]))


def walk(p,root,length):
    law=[1]+[0]*(p-1)
    z=1
    for _ in range(length):
        law=[c+law[(i-z)%p] for i,c in enumerate(law)]
        z=z*root%p
    require(sum(law)==2**length,"walk mass")
    return law


def measure(d):
    f=len(cyclo(d))-1
    k=min(6,f-1)
    N=d*((4*k+d-1)//d)
    primes=[p for p in range(d+1,301,d)
            if not any(p%i==0 for i in range(2,isqrt(p)+1))]
    roots=[]
    for p in primes:
        rr=[a for a in range(1,p) if pow(a,d,p)==1 and
            all(pow(a,j,p)!=1 for j in range(1,d) if d%j==0)]
        require(len(rr)==f,"number of prime ideals")
        roots.extend((p,a,[pow(a,j,p) for j in range(k)]) for a in rr)
    total=0
    for p,a,_ in roots:
        left=walk(p,a,k)
        cnt=sum(c*c for c in left)
        total+=cnt
        full=walk(p,a,N)
        r=N-2*k
        end=walk(p,a,r)
        # Nonconstant Fourier maximum squared is at most
        # p*sum(end^2)/4^r-1 by Parseval. Check Cauchy-Schwarz without roots.
        dev=max(0,p*full[0]-2**N)
        require(dev**2<=p*p*cnt*cnt*(p*sum(c*c for c in end)-4**r),"Fourier inequality")
    direct=norm_pairs=0
    max_hits=0
    for delta in product((-1,0,1),repeat=k):
        if not any(delta):
            continue
        Ndelta=norm(delta,d)
        require(0<Ndelta<=k**f,"cyclotomic norm")
        v=Counter(p for p,a,powers in roots if sum(i*j for i,j in zip(delta,powers))%p==0)
        mass=2**delta.count(0)
        hits=sum(v.values())
        require(Ndelta%prod(p**a for p,a in v.items())==0,"ideal norm product")
        require((d+1)**hits<=k**f,"averaged bound on a single difference")
        direct+=mass*hits
        norm_pairs+=mass
        max_hits=max(max_hits,hits)
    require(norm_pairs==4**k-2**k,"difference mass")
    require(direct+len(roots)*2**k==total,"sum by residues = sum by common differences")
    return dict(order=d,phi=f,short_length=k,walk_length=N,split_primes=len(primes),
                ideals=len(roots),summed_collision_pairs=total,
                diagonal_pairs=len(roots)*2**k,off_diagonal=direct,
                max_simultaneous_split_divisors=max_hits)


def run():
    return dict(split_ideals=[measure(d) for d in range(3,16)])


if __name__=="__main__":
    print(run())
