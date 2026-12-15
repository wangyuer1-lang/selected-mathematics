"""Small exact checks for the spatial rank method. Standard Python only.

The 48-element signed-permutation calculation is an example of a translate
span for a finite group. It does not model all rotations in real space.
"""
from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm
from collections import Counter

X = ((-1,-1,0),(-1,0,-1),(1,-1,0),(1,0,1))
Y = ((-1,-1,0),(-1,0,-1),(-1,1,0),(1,0,1))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


def edges(S):
    return tuple(sorted(sum((u-v)**2 for u,v in zip(x,y)) for x,y in combinations(S,2)))


def triangles(S):
    return Counter(edges(T) for T in combinations(S,3))


def step(column,basis):
    """Exact echelon step by fraction-free cross multiplication and gcd."""
    for j,w in sorted(basis.items()):
        if not column[j]:
            continue
        column=[a*w[j]-b*column[j] for a,b in zip(column,w)]
        h=gcd(*column)
        if h>1:
            column=[v//h for v in column]
    for j,a in enumerate(column):
        if a:
            basis[j]=column
            return


def ranks():
    group=list(product(permutations(range(3)),product((-1,1),repeat=3)))
    def move(A,P):
        perm,sign=A
        return frozenset(tuple(sign[i]*x[perm[i]] for i in range(3)) for x in P)
    views=[move(a,P) for P in (X,Y) for a in group]
    vertices=sorted(set().union(*views))
    assert len(group)==48 and len(vertices)==12
    basis={}
    result=[]
    for k in range(2,6):
        nonzero=0
        for U in combinations(vertices,k):
            if all(abs(dot(x,y))==2 for x,y in combinations(U,2)):
                continue
            U=frozenset(U)
            col=[int(U<=V) for V in views]
            if not any(col):
                continue
            nonzero+=1
            step(col,basis)
        g=gcd(len(basis),len(group))
        result.append(dict(size=k,nonzero=nonzero,dimension=len(basis),
                           rank=str(len(basis)//g)+'/'+str(len(group)//g)))
    assert len(basis)==len(set(views))==result[-2]['dimension']
    return result


def primes(n):
    return [m for m in range(2,n) if all(m%j for j in range(2,isqrt(m)+1))]


def denominators():
    # Finite illustration for real cyclotomic fields of conductors c.
    P=primes(12000)
    rows=[]
    for c in [1,5,7,8,9,11,12,13,15,16,20,24,28,35,60,90,105]:
        good=[p for p in P if p>211 and ((p-1)%c==0 or (p+1)%c==0)]
        h=gcd(*(2*p*(p*p-1) for p in good))
        m=lcm(c,12)
        assert h==4*m,(c,h,m)
        rows.append(dict(conductor=c,primes=len(good),gcd=h,bound=2*h+7))
    return rows


def orthogonal():
    result=[]
    for p in [3,5,7,11]:
        unit=[v for v in product(range(p),repeat=3) if dot(v,v)%p==1]
        orders=[0,0]
        for x in unit:
            for y in unit:
                if dot(x,y)%p:continue
                for z in unit:
                    if dot(z,x)%p or dot(z,y)%p:continue
                    d=det(x,y,z)%p
                    assert d in (1,p-1)
                    orders[d!=1]+=1
        assert orders==[p*(p*p-1)]*2
        result.append(dict(prime=p,full=sum(orders),direct=orders[0]))
    return result


def run():
    assert edges(X)==edges(Y)==(2,2,4,6,6,8)
    assert triangles(X)[(2,4,6)]==2 and not triangles(Y)[(2,4,6)]
    for P in (X,Y):
        assert det(*(tuple(a-b for a,b in zip(x,P[0])) for x in P[1:]))
    face=[dict(squares=' '.join(map(str,t)),X=triangles(X)[t],Y=triangles(Y)[t])
          for t in sorted(set(triangles(X))|set(triangles(Y)))]
    return dict(edge_squares=edges(X),faces=face,translation_ranks=ranks(),
                denominators=denominators(),finite_orders=orthogonal())


if __name__=='__main__':
    print(run())
