"""ACR-V01. Check sufficient conditions for generic identifiability, not all inputs."""
from math import gcd, prod
from functools import lru_cache
import csv
from pathlib import Path
P=1000003

@lru_cache(None)
def phi(n):return sum(gcd(i,n)==1 for i in range(1,n+1))
def L(m):return sum(phi(d) for d in range(1,m+1))
def threshold(g):
    m=1
    while 2*L(m)<=g:m+=1
    return m

def multiply(a,b):
    c=[0]*(len(a)+len(b)-1)
    for j,y in enumerate(b):
        if y:
            for i,x in enumerate(a):c[i+j]+=x*y
    return tuple(c)
def divrem(a,b):
    c=list(a)
    q=[0]*max(0,len(a)+1-len(b))
    assert b[-1]==1
    for i in range(len(q)-1,-1,-1):
        q[i]=c[i+len(b)-1]
        for j,z in enumerate(b):c[i+j]-=z*q[i]
    return tuple(q),tuple(c[:len(b)-1])
@lru_cache(None)
def cyclo(n):
    val=(-1,)+(0,)*(n-1)+(1,)
    for i in range(1,n):
        if n%i==0:
            val,r=divrem(val,cyclo(i))
            assert not any(r)
    assert len(val)==phi(n)+1
    return val
@lru_cache(2500)
def basis(D):
    return multiply(basis(D[:-1]),cyclo(D[-1])) if D else (1,)
@lru_cache(None)
def ramanujan(n,i):
    return (n if i%n==0 else 0)-sum(ramanujan(d,i%d) for d in range(1,n) if n%d==0)
def matrix(g,D,orders,plus=0):
    B=basis(D)
    l=len(B)-1
    h=g-2*l+plus
    return [[sum(b*ramanujan(r,(g-l-j+i)%r) for i,b in enumerate(B))
             for j in range(h)] for r in orders]
def rows_mod(A):
    chosen=[]
    rows={}
    for i,row in enumerate(A):
        r=[x%P for x in row]
        for j in range(len(r)):
            a=r[j]
            if not a:continue
            if j in rows:
                r=[(x-a*y)%P for x,y in zip(r,rows[j])]
            else:
                k=pow(a,-1,P)
                rows[j]=[(x*k)%P for x in r]
                chosen.append(i)
                break
    return chosen
def determinant(A):
    # Bareiss with row interchanges, computed independently over Z.
    a=[row[:] for row in A]
    n=len(a)
    sign=pivot=1
    for j in range(n-1):
        k=next((i for i in range(j,n) if a[i][j]),None)
        if k is None:return 0
        if k!=j:
            a[k],a[j]=a[j],a[k]
            sign=-sign
        for i in range(j+1,n):
            for l in range(j+1,n):
                z=a[i][l]*a[j][j]-a[i][j]*a[j][l]
                assert z%pivot==0
                a[i][l]=z//pivot
        pivot=a[j][j]
    return sign*a[-1][-1]
def distinct(g,D,r):
    B=basis(D)
    l=len(B)-1
    values=set()
    for a in range(1,r+1):
        if gcd(a,r)!=1:continue
        z=[0]*r
        for i,b in enumerate(B):z[a*(g-l+i)%r]+=b
        values.add(divrem(z,cyclo(r))[1])
    return len(values)==phi(r)

def evaluate(g,m,D):
    h=g-2*sum(phi(t) for t in D)
    R=[r for r in range(1,m+1) if r not in D]
    if not 1<=h<=len(R):return None
    M=matrix(g,D,R)
    rows=rows_mod(M)
    if len(rows)<h:return None
    kept=[R[i] for i in rows]
    det=determinant([M[i] for i in rows])
    assert det
    return (h,kept,det,[r for r in R if h>=2 or distinct(g,D,r)])
def subsets(m,k,i=1):
    if k<0:return
    if not k:
        yield ()
        return
    if i>m or k>L(m)-L(i-1):return
    for D in subsets(m,k-phi(i),i+1):yield (i,)+D
    yield from subsets(m,k,i+1)
def find(g,m):
    target=g//2+1
    covered=set(range(1,min(2,m)+1))
    out=[]
    for h in range(2+(g&1),m+1,2):
        for D in subsets(m,(g-h)//2):
            if len(D)+h>m:continue
            if all(r in D or r in covered for r in range(3,m+1)):continue
            result=evaluate(g,m,D)
            if not result:continue
            d,keep,det,new=result
            if not set(new)-covered:continue
            out.append((D,d,keep,det,new))
            covered.update(new)
            if sum(map(phi,covered))>=target:return out,covered
    if g%2:
        for D in subsets(m,(g-1)//2):
            if all(r in D or r in covered for r in range(3,m+1)):continue
            result=evaluate(g,m,D)
            if not result:continue
            d,keep,det,new=result
            if not set(new)-covered:continue
            out.append((D,d,keep,det,new))
            covered.update(new)
            if sum(map(phi,covered))>=target:return out,covered
    return None,covered

def finish(g,m,R):
    R=tuple(sorted(R))
    delta=g-2*sum(map(phi,R))
    if delta<0:return "pointwise"
    if delta*(delta+1)<2*(g-1):return "one equation"
    if delta>=2 and delta*(delta+1)==2*(g-1) and all(r in R or phi(r)==2 for r in range(1,m+1)):return "quadratic tie"
    MM=sorted((phi(r) for r in range(1,m+1) if r not in R),reverse=True)
    E=sum(MM)
    if E<=g:
        for b in range(1,len(MM)+1):
            w=sum(MM[:b])
            h=g-2*(L(m)-w)
            if h>=0 and h*(h+1)>=b*(2*(g-w)+b+1):break
        else:return "several equations"
    if delta+1<=m-len(R):
        test=matrix(g,R,[r for r in range(1,m+1) if r not in R],1)
        rr=rows_mod(test)
        if len(rr)==delta+1:
            assert determinant([test[i] for i in rr])
            return "last matrix"
    return False

from random import Random
from collections import Counter
from functools import cache
def subchoice(opts,t,rng):
    if t<0:return None
    rng.shuffle(opts)
    reach=1
    lst=[]
    for j in opts:
        lst.append(reach)
        reach=reach|(reach<<phi(j))
    if (reach>>t)&1==0:return None
    picked=[]
    for j,z in zip(opts[::-1],lst[::-1]):
        if (t>=phi(j) and (z>>(t-phi(j)))&1) and ((z>>t)&1==0 or rng.random()<.7):
            picked.append(j)
            t-=phi(j)
    assert t==0
    return picked
def fastfind(g,m,rounds=4):
    rng=Random(7777700+1000*g+m)
    target=g//2+1
    covered={1,2}
    out=[]
    if finish(g,m,covered):return out,covered
    J=set(range(1,m+1))
    seen=set()
    for h in ([3,1,5] if g%2 else [2,4]):
        t=L(m)-(g-h)//2
        U=sorted((p for p in J-covered if phi(p)+h-1<=t),key=lambda p:-phi(p))
        if not U:continue
        for _ in range(rounds):
            for r in U:
                if r in covered:continue
                E=subchoice(list(J-{r}),t-phi(r),rng)
                if E is None or len(E)+1<h:continue
                D=tuple(sorted(J-set(E)-{r}))
                if D in seen:continue
                seen.add(D)
                result=evaluate(g,m,D)
                if not result:continue
                d,keep,det,new=result
                if not set(new)-covered:continue
                out.append((D,d,keep,det,new))
                covered.update(new)
                if finish(g,m,covered):return out,covered
    return None,covered

def encode(s):
    return " ".join(map(str,s))
def generate():
    import time
    start=time.time()
    counter=Counter()
    rules=Counter()
    results=[]
    certificates=[]
    for g in range(4,1025):
        lo=threshold(g)
        for m in range(lo,lo+4):
            ss,R=fastfind(g,m,4)
            if ss is not None:break
        if ss is None:raise ValueError(g)
        rule=finish(g,m,R)
        counter[m-lo]+=1
        rules[rule]+=1
        results.append([g,lo,m,rule,encode(sorted(R)),len(ss)])
        for D,h,keep,det,new in ss:
            certificates.append([g,m,encode(D),h,encode(keep),det,encode(new)])
        if g%128==0:print(g,counter,round(time.time()-start,1),flush=True)
    print(counter,rules,len(certificates))
    print([g for g,lo,m,*_ in results if lo==m])
    for name,header,rows in [('bounds','g,m0,upper,closing_rule,covered_orders,number_of_minors',results),('minors','g,m,D,h,rows,det,orders_obtained',certificates)]:
        with open('new-'+name+'.csv','x',encoding='ascii',newline='') as fp:
            wr=csv.writer(fp)
            wr.writerow(header.split(','))
            wr.writerows(rows)
if __name__=='__main__':generate()
