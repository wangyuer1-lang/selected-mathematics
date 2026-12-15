"""Finite checks for ACR-A04. Requires numpy. No external data."""
from collections import defaultdict
from math import prod
from itertools import product, combinations, permutations
import numpy as np

def table(moduli):
    g = list(product(*(range(q) for q in moduli)))
    idx = {x:i for i,x in enumerate(g)}
    return np.array([[idx[tuple((a+b)%q for a,b,q in zip(x,y,moduli))]
                      for x in g] for y in g], dtype=np.int64)

def corr(zz,plus,arr):
    # arr has one row per ordered tuple
    out = np.ones((len(arr),len(plus)),dtype=np.int64)
    for i,z in enumerate(zz):
        out*=z[plus[arr[:,i]]]
    return out.sum(axis=1)

def centre(v,n,k):
    # n^k times full centering, with integer operations only
    z=v.reshape((n,)*k)
    for i in range(k):
        z=n*z-z.sum(axis=i,keepdims=True)
    return z.ravel()

def point_checks(moduli,k):
    P=table(moduli)
    n=len(P)
    arr=np.array(list(product(range(n),repeat=k)),dtype=np.int64)
    x=np.array([(3*i*i+11*i+5)%7-3 for i in range(n)],dtype=np.int64)
    y=np.array([(5*i*i+2*i+4)%5-2 for i in range(n)],dtype=np.int64)
    cx=corr([x]*k,P,arr)
    cy=corr([y]*k,P,arr)
    assert int(cx@cy)==n*sum(int(a)**k for a in (x[P]*y[None,:]).sum(axis=1))
    f=y-x
    B=sum(corr([x]*i+[f]+[x]*(k-1-i),P,arr) for i in range(k))
    allterms=[corr([f if (mask>>i)&1 else x for i in range(k)],P,arr)
              for mask in range(1<<k)]
    assert np.array_equal(sum(allterms),cy)
    assert np.array_equal(sum(allterms[1<<j] for j in range(k)),B)
    assert np.array_equal(centre(cx,n,k),corr([n*x-x.sum()]*k,P,arr))
    assert np.array_equal(centre(B,n,k),
        sum(corr([n*x-x.sum()]*i+[n*f-f.sum()]+[n*x-x.sum()]*(k-1-i),P,arr)
            for i in range(k)))
    z=(cy-cx).reshape((n,)*k)
    pc=centre(cy-cx,n,k).reshape((n,)*k)
    A=arr
    D=arr[::-1].copy()
    for j in range(k):
        D[:,j]=(D[:,j]+j)%n
    def diff(L):
        return sum((-1)**sum(w)*L[tuple(D[:,i] if b else A[:,i]
                        for i,b in enumerate(w))] for w in product((0,1),repeat=k))
    assert np.array_equal(n**k*diff(z),diff(pc))
    # Check Fourier normalization separately in floating point.
    fx=np.fft.fftn(x.reshape(moduli),norm='ortho').ravel()
    inv=np.argmin(P,axis=1)
    u=np.zeros(len(arr),dtype=np.int64)
    for i in range(k):
        u=P[u,arr[:,i]]
    assert np.array_equal(P[np.arange(n),inv],np.zeros(n))
    w=np.prod(np.abs(fx[arr[u==0]])**2,axis=1)
    assert abs(int(cx@cx)-n**2*w.sum())<1e-5
    print('array',moduli,'k',k,'ordered tuples',len(arr),
          'nonzero first variations',int((B!=0).sum()))

def cubic_derivative(moduli):
    # Sum the first variation over all signs and distinct ordered triples.
    P=table(moduli)
    n=len(P)
    arr=np.array(list(permutations(range(n),3)),dtype=np.int64)
    Z=np.array(list(product((-1,1),repeat=n)),dtype=np.int64)
    U=np.array([v for v in product((-1,0,1),repeat=n)
                if 1<=sum(a!=0 for a in v)<=2],dtype=np.int64)
    h=np.array([j for j in range(n) if P[j,j]==0])
    f2=(U**2).sum(axis=1)
    extra=sum((U[:,P[j]]*U).sum(axis=1) for j in h if j!=0)
    assert np.all(extra>=-f2)
    # Gram matrix of the derivative with respect to the signal entries.
    gram=np.zeros((n,n),dtype=np.int64)
    diag=np.zeros_like(gram)
    for a,b,c in arr:
        r=np.zeros_like(Z)
        for i,j,k in [(a,b,c),(b,a,c),(c,a,b)]:
            # derivatives for f(position) sum two other X entries in product
            v=np.empty_like(Z)
            v[:,P[i]]=Z[:,P[j]]*Z[:,P[k]]
            r+=v
            diag+=v.T@v
        gram+=r.T@r
    # The self terms include the extra contribution from order-two shifts.
    lhs=np.sum((U@diag)*U,axis=1)*(n-1)
    rhs=3*len(arr)*len(Z)*((n-1)*f2+extra)
    assert np.array_equal(lhs,rhs)
    values=np.sum((U@gram)*U,axis=1)/(f2*len(arr)*len(Z))
    print('cubic',moduli,'directions',len(U),'|G[2]|',len(h),
          'mean square / energy range',float(values.min()),float(values.max()))

def lists(moduli,k,letters):
    P=table(moduli)
    n=len(P)
    canon=lambda S:min(tuple(sorted(P[j,list(S)])) for j in range(n))
    sets=list(combinations(range(n),k))
    orbit=defaultdict(list)
    for a in sets:orbit[canon(a)].append(a)
    for a,l in orbit.items():
        assert n<=len(l)*k and n%len(l)==0
    reps=np.array(list(orbit))
    classes=defaultdict(set)
    negative=0
    for v in product(letters,repeat=n):
        x=np.array(v)
        rec=tuple(corr([x]*k,P,reps))
        tag=(tuple(sorted(v)),rec)
        classes[tag].add(min(map(tuple,x[P])))
        if letters==(-1,1) and k%2==0 and sum(v)==0:
            assert tuple(corr([-x]*k,P,reps))==rec
            if not np.any(np.all(x[P]==(-x)[None,:],axis=1)):
                negative+=1
    num=sum(map(len,classes.values()))
    ambiguous=sum(len(s) for s in classes.values() if len(s)>1)
    print('lists',moduli,k,letters,'inputs',len(letters)**n,'classes of sets',len(reps),
          'input orbits',num,'ambiguous orbits',ambiguous,
          'balanced inequivalent negative inputs',negative)


def alternating_star(moduli):
    from collections import Counter
    n=prod(moduli)
    P=table(moduli)
    inv=np.argmin(P,axis=1)
    ntest=0
    low=None
    high=0
    # For each group compare literal and collected variances on the sign cube.
    arr=np.array(list(product(range(n),repeat=3)))
    f=np.zeros(n,dtype=np.int64)
    f[0],f[1]=1,-1
    Z=np.array(list(product((-1,1),repeat=n)),dtype=np.int64)
    derivative=np.array([sum(corr([z]*i+[f]+[z]*(2-i),P,arr)
                            for i in range(3)).reshape((n,)*3) for z in Z])
    for tup in list(permutations(range(n),6))[::137]:
        c=Counter()
        alt=np.zeros(len(Z),dtype=np.int64)
        for w in product((0,1),repeat=3):
            a=tuple(tup[2*j+w[j]] for j in range(3))
            sign=(-1)**sum(w)
            alt+=sign*derivative[(slice(None),)+a]
            for i in range(3):
                for l in (0,1):
                    base=P[inv[a[i]],l]
                    edge=tuple(sorted(P[base,a[j]] for j in range(3) if i!=j))
                    c[edge]+=sign*f[l]
        rebuilt=sum(val*Z[:,i]*Z[:,j] for (i,j),val in c.items())
        assert np.array_equal(alt,rebuilt)
        v=sum(val**2 for val in c.values())
        assert int(alt@alt)==len(Z)*v
        low=min(low,v) if low is not None else v
        high=max(high,v)
        ntest+=1
    print('alternating cubic',moduli,'distinct corner choices',ntest,
          'exact variance range before normalization',low,high)

def layer():
    P=table((9,2))
    x=np.array(list(map(int,'110001110010100100')))
    y=x.copy()
    y[1::2]=np.roll(x[1::2],1)
    assert not np.any(np.all(y[P]==x[None,:],axis=1))
    for k in [3,4,5]:
        sets=np.array(list(combinations(range(len(x)),k)))
        mask=np.all((sets%2)==(sets[:,0:1]%2),axis=1)
        a=corr([x]*k,P,sets)
        b=corr([y]*k,P,sets)
        assert np.array_equal(a[mask],b[mask]) and np.any(a!=b)
        print('layer shift k',k,'one-layer sets',int(mask.sum()),'equal overall',
              int((a==b).sum()),'all sets',len(sets))

if __name__=='__main__':
    for moduli in [(7,),(8,),(2,2,2),(3,3)]:
        for k in (3,4):
            point_checks(moduli,k)
            for letters in [(0,1),(-1,1)]:
                lists(moduli,k,letters)
        cubic_derivative(moduli)
        alternating_star(moduli)
    layer()
    print('All checks passed.')
