"""Check the finite arithmetic and the explicit integer equality examples."""
from math import gcd
from itertools import product

def main():
    # phi(m)^2 / m is at least 1/2, prime power by prime power.
    allowed=[m for m in range(7,2*6**2+1)
             if sum(gcd(a,m)==1 for a in range(m))<=6]
    assert allowed==[7,8,9,10,12,14,18]
    for m in allowed:
        a=next(a for a in (2,3,5) if gcd(a,m)==1)
        assert a+1<7 and a%m not in (1,m-1)
    cos6=(2,1,-1,-2,-1,1)
    for d in (1,2):
        G=[x for x in product(range(6),repeat=d)
           if d==1 or (x[0]+x[1])%2==0]
        assert len(G)==(6 if d==1 else 18)
        f=[2*d+1+sum(cos6[j] for j in x) for x in G]
        assert min(f)>0
        # Exact DFT in Z[zeta_6] with zeta_6**2=zeta_6-1.
        re=(1,0,-1,-1,0,1)
        im=(0,1,1,0,-1,-1)
        reps=set()
        for w in product(range(6),repeat=d):
            freq=tuple(sum(a*b for a,b in zip(x,w))%6 for x in G)
            if freq in reps:continue
            reps.add(freq)
            axis=any(freq==tuple(sign*x[j]%6 for x in G)
                     for sign in (1,-1) for j in range(d))
            z=tuple(sum(t*base[-h%6] for t,h in zip(f,freq)) for base in (re,im))
            assert z==((2*d+1 if not any(freq) else int(axis))*len(G),0)
        assert len(reps)==len(G)
        print("Order five, free dimensions",d,"quotient",len(G),"integer range",min(f),max(f))

if __name__=="__main__":
    main()
