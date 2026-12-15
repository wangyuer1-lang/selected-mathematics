"""Small independent checks for the actions in the first section."""
from math import comb
from itertools import product


def check():
    for n in range(2,11):
        for r in (1,2,5):
            c = {}
            for x in product(range(2),repeat=n):
                if sum(x)%2 == 0:
                    k = 2*r*x.count(0)
                    c[k] = c.get(k,0)+1
            assert c == {2*r*j:comb(n,j) for j in range(n+1) if (n-j)%2==0}
    print("Even flip actions checked for 27 parameter pairs.")
    for p in (2,3,5,7,11):
        c = [0]*(p+1)
        for a in range(1,p):
            for b in range(p):
                c[sum((a*x+b)%p==x for x in range(p))] += 1
        assert [c[0],c[1],c[p]] == [p-1,p*(p-2),1]
    print("Affine actions checked for five primes.")


if __name__ == "__main__":
    check()
