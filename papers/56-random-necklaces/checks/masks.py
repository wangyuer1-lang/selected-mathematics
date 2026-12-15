"""Exact binary and signed cyclic checks, no external packages.
Low bit = first site. Counts include both directions at a diameter.
The support-conditioned linear decoder enumerates all its affine solutions.
"""
from itertools import combinations
from fractions import Fraction as F
from collections import Counter


def rot(w,m,t):
 t%=m
 return ((w<<t)|(w>>(m-t)))&((1<<m)-1)
def autoc(w,n):return tuple((w&rot(w,n,t)).bit_count() for t in range(1,n//2+1))
def mask(w,m):return (w^(w>>m))&((1<<m)-1)
def bitstr(w,n):return bin(w)[2:].zfill(n)[::-1]
def inv(w,n):return int(bitstr(w,n),2)
def mot(w,n,r=False):
 g=inv(w,n)
 a=[rot(w,n,j) for j in range(n)]
 if r:a.extend(rot(g,n,j) for j in range(n))
 return set(a)

def check(b,msg):
    if not b:
        raise ArithmeticError(msg)


def constants():
    # Evaluate a rigorous interval for log(x) from an atanh expansion.
    def logs(x):
        h=0
        while x<1:
            x*=2
            h-=1
        z=(x-1)/(x+1)
        lo=2*sum(z**i/i for i in range(1,31,2))
        hi=lo+2*z**31/(31*(1-z*z))
        return lo,hi,h
    L,U,_=logs(F(2))
    def log2(x):
        low,high,h=logs(x)
        return low/U+h,high/L+h
    def H(p):
        return tuple(-p*a-(1-p)*b for a,b in zip(log2(p),log2(1-p)))
    for a,b,c,d in [(1,100,81,1000),(1,8,544,1000),(177,1000,6735,10000),(53,200,8343,10000)]:
        check(H(F(a,b))[1]<F(c,d),"entropy")
    check(H(F(47,100))[0]>F(997,1000),"conditioning cost")
    check(100**100000 > 2**99700*(47**47*53**53)**1000,"conditioning cost")
    check(100**1000 > 2**914*53**1000,"small weight cost")
    check(147**77>2**100*53**77,"derivative")
    check(77*8343-77*5000-265000+3000<0,"cutoff")
    check(4*1000-165*770 < -120000,"joint exponent")
    return 9


def basis(V):
    piv={}
    for x in V:
        while x:
            h=x.bit_length()-1
            if h not in piv:
                piv[h]=x
                break
            x^=piv[h]
    return tuple(piv.values())


def rows(v,m):
    return [rot(v,m,t)^rot(v,m,-t) for t in range(1,(m-1)//2+1)]


def affine(eq):
    """Solve binary equations given as (row mask, target bit)."""
    piv={}
    def remove(x):
        y=0
        for k in sorted(piv):
            row,rhs=piv[k]
            if (row&x).bit_count()%2 != rhs:
                y^=1<<k
                x^=1<<k
        return y|x
    for x,t in eq:
        while x:
            k=x.bit_length()-1
            if k not in piv:
                piv[k]=x,t
                break
            z,b=piv[k]
            x^=z;t^=b
        if not x and t:
            return None,piv
    return remove,piv


def subsets_of(v):
    w=v
    while True:
        yield w
        if not w:return
        w=(w-1)&v


def vectors(v,m):
    M=rows(v,m)
    return [a for a in subsets_of(v) if all((a&r).bit_count()%2==0 for r in M)]


def ring(limit=12):
    total=0
    ranks=0
    for m in range(1,limit+1):
        for v in range(1<<m):
            R=basis(rows(v,m))
            w=rot(inv(v,m),m,1)
            r=len(basis(rot(u,m,t) for u in (v,w) for t in range(m)))
            check(r-2<=2*len(R)<=r,"cyclic ideal rank")
            check(all((a&b).bit_count()%2==0 for a in R for b in R),"self-orthogonal")
            if v:check(v.bit_count()*r>=m,"window")
            K=vectors(v,m)
            check(len(K)==1<<(v.bit_count()-len(basis(x&v for x in R))),"kernel dimension")
            total+=1
            for a in K:
                b=v^a
                if not 0<a.bit_count()<=b.bit_count():continue
                U=basis(rows(a,m))
                check(all((x&y).bit_count()%2==0 for x in R for y in U),"cross containment")
                d=sum(1 for x in K if not x&a).bit_length()-1
                c=rot(inv(a,m),m,1)
                ra=len(basis(rot(x,m,t) for x in (a,c) for t in range(m)))
                check(2*len(basis(x&b for x in U))>=2*(b.bit_count()-d-1)-m+ra,"restricted rank")
                ranks+=1
    return dict(lengths=limit,masks=total,restricted_ranks=ranks)


def signed_values(v,z,m):
    return [0 if not v>>i&1 else (1-2*(z>>i&1)) for i in range(m)]


def signed_corr(u,eps):
    m=len(u)
    return [sum(u[i]*u[(i+t)%m]*(eps if i+t>=m else 1) for i in range(m)) for t in range(m)]


def decode_signs(v,c,eps):
    m=len(c)
    delta=[y-x for x,y in zip(c,signed_corr(signed_values(v,0,m),eps))]
    if any(d%2 for d in delta):return []
    eq=[(row&v,delta[j+1]//2%2) for j,row in enumerate(rows(v,m))]
    solve,piv=affine(eq)
    if solve is None:return []
    free=v^sum(1<<k for k in piv)
    cand=[solve(x) for x in subsets_of(free)]
    # This also checks any redundant offsets and the zero offset.
    return [z for z in cand if all((a-b)%4==0 for a,b in zip(signed_corr(signed_values(v,z,m),eps),c))]


def decoder(v,m,size,readings):
    # Each entry is a residue modulo 4 of the binary pair count, except size is exact.
    if len(readings)!=m:raise ValueError("one binary residue per offset 1..m")
    a=[size]+list(readings)+list(reversed(readings[:-1]))
    C=[4*y-4*size+2*m for y in a]
    f=[C[i]+C[i+m] for i in range(m)]
    g=[C[i]-C[i+m] for i in range(m)]
    if any(y%4 for y in f+g):return []
    zmask=v^((1<<m)-1)
    z=decode_signs(zmask,[y//4 for y in f],1)
    w=decode_signs(v,[y//4 for y in g],-1)
    ans=[]
    for i in z:
        for j in w:
            lo=(1<<m)-1-i-j
            h=lo|((lo^v)<<m)
            if h.bit_count()==size and all((r-s)%4==0 for r,s in zip(autoc(h,2*m),readings)):
                ans.append(h)
    return sorted(ans)


def small(limit=9):
    records=[]
    for m in range(2,limit+1):
        n=2*m
        counts=Counter()
        for x in range(1<<n):
            v=mask(x,m)
            c=autoc(x,n)
            for t in range(1,1+m//2):
                check((c[t-1]+c[m-t-1])%2==autoc(v,m)[t-1]%2,"fold")
            counts[v,x.bit_count(),tuple(z%4 for z in c)]+=1
        good=good_unbalanced=unbalanced=0
        for (v,k,c),num in counts.items():
            if k!=m:unbalanced+=num
            if num==1+(v!=0):
                good+=num
                if k!=m:good_unbalanced+=num
        if m<=6:
            for key,num in counts.items():
                v,k,c=key
                ans=decoder(v,m,k,c)
                check(len(ans)==num and len(set(ans))==num,"complete decoder")
        records.append(dict(length=n,inputs=1<<n,unique_to_half_turn=good,
                            unbalanced=unbalanced,unbalanced_unique=good_unbalanced))
    return records


def example():
    n=20;m=10;x=35135
    y=18655
    v=mask(x,m)
    u=mask(y,m)
    c=autoc(x,n)
    check(c==autoc(y,n)==(5,4,5,4,3,3,4,3,3,4),"exact pair record")
    check(x.bit_count()==y.bit_count()==9 and y not in mot(x,n,True),"different classes")
    exact=[]
    for J in combinations(range(n),9):
        a=sum(1<<i for i in J)
        if autoc(a,n)==c:exact.append(a)
    check(set(exact)==mot(x,n,True)|mot(y,n,True),"exact list")
    seen=lambda z,j:tuple(i%j for i in z)
    M=[t for t in range(1<<m) if (t.bit_count()-9)%2==0 and seen(autoc(t,m),2)==seen(autoc(v,m),2)]
    prefix=[sum((t^v)%2**s==0 for t in M) for s in range(m+1)]
    check(prefix[5]==1 and len(M)==40,"prefix")
    def expand(h):
        for t in range(1<<m):
            a=t|((t^h)<<m)
            if a.bit_count()==9:yield a
    mask_sizes=[sum(seen(autoc(t,n),j)==seen(c,j) for t in expand(v)) for j in (1,2,4)]
    check(mask_sizes==[320,20,2],"moduli")
    ans=decoder(v,m,9,seen(c,4))
    check(set(ans)=={x,rot(x,n,m)},"decoded")
    return dict(length=n,x=bitstr(x,n),y=bitstr(y,n),mask_x=bitstr(v,m),mask_y=bitstr(u,m),
                counts=c,all_exact=len(exact),dihedral_classes=2,mask_list_size_by_prefix=prefix,
                lists_with_mask_size_parity_mod4=mask_sizes,answers=[bitstr(q,n)for q in ans])


def run():
    return dict(numerical_inequalities=constants(),example=example(),ring=ring(),exhaustion=small())


if __name__=="__main__":
    import json
    print(json.dumps(run(),indent=2))
