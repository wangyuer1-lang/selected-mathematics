"""Order-three splitting, ternary tests, rank identities and entropy inequalities.
All logical comparisons use integers and fractions. Standard library only.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from random import Random
from functools import lru_cache
from even import bitwords, cross
from sets import rot, inverse, require
from masks import autoc


def odd_counts(n):
    require(n%2==1,"odd length")
    # The odd lengths have no balanced stratum. Work on smaller weights.
    hist={}
    for w,p in bitwords(n):
        k=w.bit_count()
        if 2*k>n:
            continue
        r=inverse(w,n)
        rv=min(rot(r,j,n) for j in range(p))
        if rv<w:
            continue
        key=bytes([k])+bytes(autoc(w,n))
        cell=hist.setdefault(key,[0,0])
        cell[0]+=2*p*(1+int(rv>w))
        cell[1]+=1
    require(sum(x[0] for x in hist.values())==2**n,"covered words")
    return dict(length=n,total=2**n,ambiguous=sum(a for a,b in hist.values() if b>1),
                maximum_orbits=max(b for a,b in hist.values()),
                distinct_binary_records=2*len(hist))


def split():
    nwords=0
    for m in range(1,6):
        for X in product((-1,1),repeat=3*m):
            P=[sum(X[j::m]) for j in range(m)]
            s=[v if abs(v)==1 else 0 for v in P]
            a=[X[j::m].index(-v) if v else 0 for j,v in enumerate(s)]
            CP=cross(P,P,1)
            CX=cross(X,X,1)
            for t in range(m):
                H=[0,0,0]
                for j in range(m):
                    q,i=divmod(j+t,m)
                    H[(a[i]-a[j]-q)%3]+=s[i]*s[j]
                for h in range(3):
                    require(3*CX[t+h*m]==CP[t]+4*(3*H[h]-sum(H)),"signed histogram")
            nwords+=1
    return nwords


def phases():
    cases=raw=linear=carry=exact=0
    alphabet=[(0,0,0)]+list(product((-1,1),range(3),range(3)))
    for m in range(1,5):
        for word in product(alphabet,repeat=m):
            first=second=third=equal=True
            for t in range(m):
                old=[0,0,0]
                new=[0,0,0]
                S=L=right=W=0
                for j,(sj,aj,dj) in enumerate(word):
                    q,i=divmod(j+t,m)
                    si,ai,di=word[i]
                    w=si*sj
                    e=(ai-aj-q)%3
                    h=(di-dj+1)%3-1
                    old[e]+=w
                    new[(e+h)%3]+=w
                    S+=w*h
                    L+=w*h*(ai-aj)
                    right+=w*(2*h*q-h*h)
                    W+=w*((e+h)//3)
                delta=[y-x for x,y in zip(old,new)]
                require(delta[1]+2*delta[2]==S-3*W,"lift to integers")
                require((delta[1]+4*delta[2]-2*L+right)%3==0,"second moment")
                first&=S%3==0
                second&=(2*L-right)%3==0
                third&=(S-3*W)%9==0
                equal&=old==new
            require(not equal or (first and second and third),"necessary tests")
            cases+=1
            raw+=int(first)
            linear+=int(first and second)
            carry+=int(first and second and third)
            exact+=int(equal)
    for h,q in product((-1,0,1),range(2)):
        vals=[(((b-q)%3)+h)//3 for b in range(3)]
        require((2*sum(vals)+h)%3==0,"carry coefficient")
    return dict(total=cases,first=raw,first_and_second=linear,all_three=carry,integer_histograms=exact)


def rank(A):
    basis={}
    for row in A:
        x=[t%3 for t in row]
        for i in range(len(x)):
            if x[i]:
                if i not in basis:
                    basis[i]=[(u*x[i])%3 for u in x]
                    break
                x=[(u-x[i]*v)%3 for u,v in zip(x,basis[i])]
    return len(basis)


def trilinear():
    rng=Random(314159265)
    trials=0
    for m in [3,4,6,7,8,9,10,12,15,18,21,27,30,37]:
        M=range(m)
        for _ in range(32):
            s,d,x,y,b=[[rng.randrange(-1,2) for _ in M] for _ in range(5)]
            g=[b[i]-b[-i] for i in M]
            u=[[s[i]*(d[i]-c) for i in M] for c in (0,1,-1)]
            G=[[g[i-j] for j in M] for i in M]
            A=[[G[i][j]*s[i]*s[j]*(d[i]-d[j]) for j in M] for i in M]
            off=[[-2*z for z in row] for row in A]
            diag=[-2*s[i]*sum(g[i-j]*u[d[i]%3][j] for j in M) for i in M]
            require(all(diag[i]==2*sum(A[i]) for i in M),"diagonal")
            require(rank(off)<=2*rank(G),"rank cost")
            val=sum(A[i][j]*(x[i]-x[j])*(y[i]-y[j]) for i in M for j in M)
            bil=sum(x[i]*(diag[i]*y[i]+sum(off[i][j]*y[j] for j in M)) for i in M)
            require(val==bil,"matrix")
            def carry(z):
                return sum(g[i-j]*s[i]*s[j]*((((z[i]-z[j]-(i<j))%3)
                           +(d[i]-d[j]+1)%3-1)//3) for i in M for j in M)
            require((carry([h+k for h,k in zip(x,y)])-carry(x)-carry(y)
                     +carry([0]*m)+2*val)%3==0,"polarization")
            for t in M:
                for i in M:
                    j=(i-t)%m
                    # Column i of L_d receives contributions with i as either endpoint.
                    k=(i+t)%m
                    entry=s[i]*(s[j]*(d[i]-d[j])+s[k]*(d[i]-d[k]))
                    require((entry+s[i]*(u[d[i]%3][j]+u[d[i]%3][k]))%3==0,"class columns")
            trials+=1
    return trials


def constants():
    def base(x):
        require(1<=x<=2,"range reduction")
        w=(x-1)/(x+1)
        a=sum(2*w**j/j for j in range(1,24,2))
        return a,a+2*w**25/(25*(1-w*w))
    ln2=base(F(2))

    @lru_cache(None)
    def log(x):
        x=F(x)
        k=0
        require(x>0,"domain")
        while x<1:
            x*=2
            k-=1
        while x>2:
            x/=2
            k+=1
        l,r=base(x)
        return l+k*ln2[int(k<0)],r+k*ln2[int(k>=0)]

    def logbase(x,b,i):
        require(x>=1,"positive logs")
        return log(x)[i]/log(b)[1-i]

    def h(x,b=2,i=1):
        return x*logbase(2/x,b,i)+(1-x)*logbase(1/(1-x),b,i)
    def sqrt_interval(x):
        scale=10**9
        l=isqrt(x.numerator*scale**2//x.denominator)
        return F(l,scale),F(l+1,scale)
    def tangent(x,k):
        d=F(184,1000)
        y=max(F(0),sqrt_interval(2*(x-d))[1]-sqrt_interval(d)[0])**2/3
        return x*logbase(F(k,k-1),3,1)+y*logbase(2*(k-1),3,1)
    def big(x):
        return 2*x*(h(x,3)-1)-x*logbase(F(3,2),3,0)+1-h(F(3,4),3,0)+tangent(x,40)+F(1,2)

    ell=logbase(F(8,3),2,0)
    require(h(F(1,100))+F(1,100)*logbase(3,2,1)<F(11,100),"near threshold")
    require(F(65,100)<ell/2 and logbase(F(8,3),2,1)<F(142,100),"maximum atom")
    require(h(F(12,100))<F(65,100) and h(F(17,100))<F(828,1000),"zero restriction")
    require(h(F(1,10))-ell/2<-F(13,100),"initial gap")
    require(logbase(3,2,1)/10-logbase(F(4,3),2,0)<-F(1,4),"small rank")
    c=logbase(3,2,1)-h(F(3,4),2,0)
    require(F(2368,100000)<logbase(3,2,0)-h(F(3,4))<=c<F(2369,100000),"density")
    z=F(184,1000)
    require(h(z)-logbase(3,2,0)/2-z*logbase(F(3,2),2,0)+c<-F(36,10000),"gap extension")
    require(c-logbase(F(3,2),2,0)/10<0,"gap start")
    require(2*log(F(2*64,36))[0]>F(100,64),"convexity")
    certificates=[("U25_at_276",tangent(F(276,1000),25),103),
                  ("U25_at_390",tangent(F(390,1000),25),678),
                  ("large_at_184",big(z),2860),("large_at_360",big(F(36,100)),2979)]
    out={}
    for name,val,cap in certificates:
        require(isinstance(val,F) and val<F(cap,10000),name)
        out[name]=dict(ceiling_at_1e8=-(-val*10**8//1),claimed_strict_upper_at_1e4=cap)
    return out


def run():
    return dict(certificates=constants(),triple_words=split(),phases=phases(),
                trilinear_cases=trilinear(),odd_lengths=[odd_counts(n) for n in range(3,22,6)])


if __name__=="__main__":
    import json
    print(json.dumps(run(),indent=2))
