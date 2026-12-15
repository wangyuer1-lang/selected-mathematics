"""Integer certificates for Toeplitz sensing. No external packages or file writes.

Run python -B checks/toeplitz.py. Indices are zero-based. The permutation sends
e_i to e_{p[i]}. A pair of coefficient polynomials x,y must satisfy Hy=Pi Hx.
The program checks explicit certificates; the general rank proof is in the paper.
"""
from fractions import Fraction
from functools import reduce
from itertools import permutations
from math import gcd, lcm
from random import Random
from collections import Counter


def require(ok, description):
    if not ok:
        raise ArithmeticError(description)


def block(b):
    return [5*j+i for j in range(b) for i in (0,4,3,1,2)]+[5*b]


def shift_rank(p,t):
    """Incidence graph, counting successful unions."""
    n=len(p)
    parent=list(range(n))
    count=0
    def root(i):
        while parent[i]!=i:
            i=parent[i]
        return i
    for i,j in enumerate(p):
        if 0<=j-t<n:
            u,v=root(i),root(j-t)
            if u!=v:
                parent[u]=v
                count+=1
    return count


def shift_matrix(p,t):
    """Build the entire permutation matrix minus the shift, then delete rows."""
    n=len(p)
    a=[[int(p[c]==r)-int(c+t==r) for c in range(n)] for r in range(n)]
    return a[max(0,t):n+min(0,t)]


def hankel(p,d,a):
    n=len(p)
    require(len(a)==n+d-1,'moment count')
    H=[a[i:i+d] for i in range(n)]
    M=[H[i]+[-x for x in H[j]] for i,j in enumerate(p)]
    return H,M


def filter_rows(p,P,Q):
    n=len(p)
    E=[[0]*(n+max(len(P),len(Q))-1) for _ in p]
    for i,j in enumerate(p):
        for k,x in enumerate(P):
            E[i][i+k]+=x
        for k,x in enumerate(Q):
            E[i][j+k]-=x
    return E


def eliminate(A):
    """Exact integer row echelon form and pivot indices, discarding row content."""
    a=[list(row) for row in A]
    n=len(a)
    piv=[]
    if n:
        for j in range(len(a[0])):
            i=len(piv)
            h=next((q for q in range(i,n) if a[q][j]),None)
            if h is None:
                continue
            a[i],a[h]=a[h],a[i]
            v=a[i][j]
            for q in range(i+1,n):
                w=a[q][j]
                if w:
                    row=[v*y-w*x for x,y in zip(a[i][j:],a[q][j:])]
                    g=reduce(gcd,row) or 1
                    a[q][j:]=[y//g for y in row]
            piv.append(j)
            if len(piv)==n:
                break
    return a,piv


def rank(A):
    return len(eliminate(A)[1])


def one_kernel(A):
    a,piv=eliminate(A)
    u=[Fraction(0)]*len(A[0])
    free=next((j for j in range(len(u)) if j not in piv),None)
    if free is None:
        return None
    u[free]=Fraction(1)
    for i in reversed(range(len(piv))):
        j=piv[i]
        u[j]=-sum(t*v for t,v in zip(a[i],u))/a[i][j]
    den=lcm(*(x.denominator for x in u))
    ans=[int(x*den) for x in u]
    require(all(sum(x*y for x,y in zip(row,ans))==0 for row in A),'kernel')
    return ans


def determinant(A):
    """Bareiss fraction-free elimination with exact division."""
    n=len(A)
    a=[list(row) for row in A]
    require(all(len(row)==n for row in a),'not square')
    last=sign=1
    for i in range(n-1):
        k=next((q for q in range(i,n) if a[q][i]),None)
        if k is None:
            return 0
        if k!=i:
            a[i],a[k]=a[k],a[i]
            sign=-sign
        for q in range(i+1,n):
            for j in range(i+1,n):
                whole,rem=divmod(a[q][j]*a[i][i]-a[q][i]*a[i][j],last)
                require(rem==0,'Bareiss division')
                a[q][j]=whole
            a[q][i]=0
        last=a[i][i]
    return sign*a[-1][-1] if n else 1


def omit(M,rr,cc):
    return [[x for j,x in enumerate(row) if j not in cc] for i,row in enumerate(M) if i not in rr]


def trim(p):
    ans=list(p)
    while ans and ans[-1]==0:
        ans.pop()
    return ans


def divide(p,q):
    p=trim(map(Fraction,p))
    q=trim(map(Fraction,q))
    require(q,'zero divisor')
    out=[Fraction(0)]*max(0,len(p)-len(q)+1)
    while len(p)>=len(q):
        i=len(p)-len(q)
        c=p[-1]/q[-1]
        out[i]=c
        for j,x in enumerate(q):
            p[i+j]-=c*x
        p=trim(p)
    return trim(out),p


def primitive(x,y):
    a,b=trim(x),trim(y)
    while b:
        a,b=b,divide(a,b)[1]
    p,r=divide(x,a)
    q,s=divide(y,a)
    require(not r and not s,'gcd')
    den=lcm(*(t.denominator for t in p+q))
    v=[int(t*den) for t in p+q]
    scale=reduce(gcd,v)*(1 if next(t for t in v if t)>0 else -1)
    v=[t//scale for t in v]
    return v[:len(p)],v[len(p):]


def certify(p,d,moments):
    """One rational trial for n>=2d. None means try a different specialization."""
    require(sorted(p)==list(range(len(p))) and 1<=d<=len(p)//2,'dimensions')
    H,M=hankel(p,d,moments)
    observed=rank(M)
    if observed==2*d:
        return {'generic_rank':observed,'USP':True}
    if rank(H)<d:
        return None
    u=one_kernel(M)
    P,Q=primitive(u[:d],u[d:])
    k=max(len(P),len(Q))-1
    r=rank(filter_rows(p,P,Q))
    if d-k-r!=2*d-observed:
        return None
    return {'generic_rank':observed,'USP':P==Q,'P':P,'Q':Q,'filter_rank':r}


def verify_example():
    p=block(9)
    n=len(p)
    d=23
    P,Q=[1,1,0,1],[1,0,1,1]
    E=filter_rows(p,P,Q)
    rel=[5*j+s for j in range(9) for s in (0,1,2)]
    for k in rel:
        require(sorted(p[k+s] for s in (0,2,3))==[k,k+1,k+3],'triple image')
        require(all(x+y+z==0 for x,y,z in zip(E[k],E[k+2],E[k+3])),'row relation')
    require(rank(E)==19 and len(rel)==27,'filter span')
    table=[]
    for t in range(-(d//2),d//2+1):
        r=shift_rank(p,t)
        s=rank(shift_matrix(p,t))
        k=abs(t)
        pp,qq=[0]*max(0,t)+[1],[0]*max(0,-t)+[1]
        require(s==r and rank(filter_rows(p,pp,qq))==k+r,'shift identity')
        require(r+2*k>d,'shift criterion')
        table.append({'t':t,'r_t':r,'matrix_rank':s,'r_t_plus_2abs_t':r+2*k,'excess_over_d':r+2*k-d})
    require(min(row['excess_over_d'] for row in table)==4,'margin')
    nonzero=[10,23,45,51]
    a=[int(i in nonzero) for i in range(n+d-1)]
    H,M=hankel(p,d,a)
    hp,hq=([sum(x*y for x,y in zip(row,u)) for row in H] for u in (P,Q))
    require(hp!=hq and all(hp[i]==hq[j] for i,j in enumerate(p)),'explicit collision')
    require(set(hp)==set(hq)=={0,1},'binary outputs')
    dets=[determinant([H[i] for i in range(24) if i!=13]),
          determinant(omit(M,{37},{26})),determinant(omit(M,{37,45},{26,45}))]
    require(dets==[-1,3,5],'integer certificates')
    answer=certify(p,d,a)
    require(answer=={'generic_rank':45,'USP':False,'P':P,'Q':Q,'filter_rank':19},'rational recovery')
    g=Random(859)
    for trial in range(3):
        other=certify(p,d,[g.randrange(-3,4) for _ in a])
        require(other==answer,'random integer certificate')
    return {'n':n,'d':d,'permutation':p,'shift_table':table,'starts':rel,'nonzero_moments':nonzero,
            'HP_support':[i for i,t in enumerate(hp) if t],'HQ_support':[i for i,t in enumerate(hq) if t],
            'determinants':dets,'recovered':answer,'additional_integer_specializations':3}


def small_permutations():
    """For each p, an exact lower bound from an integer sample and an upper
    bound from shifts (when present). No inference from near-zero determinants."""
    g=Random(38837)
    counts={}
    for n in range(2,9):
        d=n//2
        observed=Counter()
        for p in permutations(range(n)):
            saving=max([0]+[d-2*abs(t)-shift_rank(p,t) for t in range(-(d//2),d//2+1)])
            target=2*d-saving
            for trial in range(4):
                a=[g.randrange(-1000,1001) for _ in range(n+d-1)]
                H,M=hankel(p,d,a)
                value=rank(M)
                require(value<=target,'wrong shift upper bound')
                if value==target:
                    break
            require(value==target,('small permutation',p,target,value))
            observed[value]+=1
        counts[n]=dict(sorted(observed.items()))
    return counts


def run():
    result=verify_example()
    for b in range(1,18):
        p=block(b)
        require([shift_rank(p,t) for t in (-2,0,1,3)]==[3*b-1,3*b,4*b,4*b-2],'cycle counts')
        require(rank(filter_rows(p,[1,1,0,1],[1,0,1,1]))==2*b+1,'family rank')
    result['small_ranks']=small_permutations()
    result['permutations_tested']=sum(sum(r.values()) for r in result['small_ranks'].values())
    return result


if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
