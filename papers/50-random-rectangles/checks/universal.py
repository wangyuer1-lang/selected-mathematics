"""Exact checks on permutation differences, fair rectangles and finite probability laws."""
from collections import Counter
from itertools import combinations,permutations,product
from fractions import Fraction as Q
from math import factorial as fac, comb
from random import Random
from decimal import Decimal, getcontext
import platform

def canonical(pi,sigma):
    plus=tuple((i,j) for i,j in enumerate(pi) if sigma[i]!=j)
    minus=tuple((i,j) for i,j in enumerate(sigma) if pi[i]!=j)
    return min((plus,minus),(minus,plus))

def group(n):
    mult=Counter(canonical(p,q) for p,q in combinations(permutations(range(n)),2))
    assert all(m==fac(n-len(d[0])) for d,m in mult.items())
    nd=Counter(n-len(d[0]) for d in mult)
    for j,count in nd.items():
        t=n-j
        ratio=sum(Q((-1)**i,fac(i)) for i in range(t+1))
        assert count==Q(fac(n)**2,2*fac(j)**2)*ratio
    print('differences',n,sorted(nd.items()),'pairs',sum(mult.values()))
    return mult

def rectangles(n):
    return product(range(1<<n), repeat=2)

def atom_value(D,x,y):
    def f(m):
        return sum((x>>i)&(y>>j)&1 for i,j in m)
    return f(D[0])-f(D[1])

def even_atom(Ds):
    """Constant coefficient by expanding cos and i*sin as Laurent polynomials."""
    mat=[{a:1-2*i for i,m in enumerate(D) for a in m} for D in Ds]
    supp=sorted(set.union(*(set(z) for z in mat)))
    vectors=[tuple(row.get(e,0) for row in mat) for e in supp]
    # Enumerate even edge sets by their vertex parity.
    mask=[(1<<(2*i))|(1<<(2*j+1)) for i,j in supp]
    parity=[0]
    for m in mask:
        parity+= [p^m for p in parity]
    cycles=[i for i,v in enumerate(parity) if v==0]
    zero=(0,)*len(Ds)
    # Laurent coefficients of 2*cos and 2*i*sin for each edge in the chosen term.
    ans=0
    for f in cycles:
        coeff=Counter({zero:1})
        for i,v in enumerate(vectors):
            sign=-1 if (f>>i)&1 else 1
            old=coeff
            coeff=Counter()
            for powers,c in old.items():
                if not c:continue
                coeff[tuple(a+b for a,b in zip(powers,v))]+=c
                coeff[tuple(a-b for a,b in zip(powers,v))]+=sign*c
        ans+=coeff[zero]
    return Q(ans,2**len(supp))

def atom_tests(n,mult):
    rng=Random(24120000+n)
    ds=list(mult)
    checked=Counter()
    def test(tup):
        p=Q(sum(all(atom_value(D,x,y)==0 for D in tup) for x,y in rectangles(n)),4**n)
        assert p==even_atom(tup)
        assert p<=Q(3,4)
        checked[len(tup)]+=1
        return p
    # Difference of identity and one cyclic shift on t active vertices.
    for t in range(2,n+1):
        p=test([canonical(tuple(range(n)),tuple(range(1,t))+(0,)+tuple(range(t,n)))])
        assert p==Q(2*comb(2*t,t),4**t)
    for r in range(1,4):
        for _ in range(6 if n>=5 else 12):
            chosen=rng.sample(ds,r)
            # Keep the finite polynomial expansion small.
            if len({e for D in chosen for m in D for e in m})<=12:
                test(chosen)
    print('exact Fourier tests, n',n,'by tuple size',sorted(checked.items()))

def moments(n,mult):
    # For every rectangle store its survival mask over differences, and vice versa.
    row=[]
    col=[0]*len(mult)
    for k,(x,y) in enumerate(rectangles(n)):
        hit=0
        for i,D in enumerate(mult):
            if not atom_value(D,x,y):
                hit|=1<<i
                col[i]|=1<<k
        row.append(hit)
    m1=sum(r.bit_count()**2 for r in col)
    m2=sum((a&b).bit_count()**2 for a,b in combinations(col,2))*2
    # Enumerate ordered pairs of rectangles, then group permutation transcripts.
    w=list(mult.values())
    ex=ex2=ey=0
    perms=list(permutations(range(n)))
    signatures=[]
    for x,y in rectangles(n):
        signatures.append(tuple(sum((x>>i)&(y>>j)&1 for i,j in enumerate(p)) for p in perms))
    other=0
    for i,ri in enumerate(row):
        for j,rj in enumerate(row):
            both=ri&rj
            num=both.bit_count()
            ex+=num
            ex2+=num*(num-1)
            other+=sum(a*(a-1)//2 for a in Counter(zip(signatures[i],signatures[j])).values())
    ey=sum(weight*c.bit_count()**2 for weight,c in zip(w,col))
    assert m1==ex and m2==ex2 and ey==other
    print('moments n',n,'designs',16**n,'E X',Q(ex,16**n),'E X(X-1)',Q(ex2,16**n),'E Y',Q(ey,16**n))
    if n==3:
        # All subsets of the 15 differences, by inclusion-exclusion vs a mask chain.
        states=Counter({(1<<len(col))-1:1})
        local=Counter(row)
        unions=Counter()
        masks=[(1<<len(row))-1]
        for c in col:masks+=[v&c for v in masks]
        for i,v in enumerate(masks):unions[v.bit_count()]+=(-1)**i.bit_count()
        for m in range(1,16):
            new=Counter()
            for a,old in states.items():
                for b,mult_b in local.items():new[a&b]+=old*mult_b
            states=new
            assert states[0]==sum(t*k**m for k,t in unions.items())
            if m in (5,10,15):print('n=3 m',m,'injectivity',Q(states[0],len(row)**m))

def location():
    getcontext().prec=55
    e=Decimal(1).exp()
    c=sum((e**(2*j))/(fac(j)**2) for j in range(60))/(2*e)
    print('c',c)
    print('j lambda_fraction')
    for j in range(10):print(j,round(e**(2*j)/(fac(j)**2)/(2*e*c),8))
    print('n m0 m0/n nearest_k predicted_at_k')
    for n in (100,1000,10000,100000):
        b=Decimal(2*comb(2*n,n))/(4**n)
        m0=(c.ln()+2*Decimal(fac(n)).ln())/(-b.ln())
        k=round(m0)
        print(n,round(m0,5),round(m0/n,6),k,round((-(b**(k-m0))).exp(),10))

if __name__=='__main__':
    print('Python',platform.python_version())
    for n in range(3,7):
        m=group(n)
        atom_tests(n,m)
        if n<=4:moments(n,m)
    location()
    print('All checks passed.')
