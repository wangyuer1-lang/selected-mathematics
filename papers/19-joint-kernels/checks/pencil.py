"""Direct exact tests for the two observation maps.
An Eisenstein integer a+b*w acts on the rational basis (1,w) by
the matrix [[a,-b],[b,a-b]], where w^2+w+1=0.
"""
from itertools import combinations, combinations_with_replacement
from collections import Counter
from math import comb,prod,gcd
from fractions import Fraction
from pathlib import Path
import sys,json

Z=(0,0)
R=(1,0)
W=(0,1)
T=(-1,-1)
A=(2,0)
B=(3,0)
def add(x,y):
    return x[0]+y[0],x[1]+y[1]
def mul(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c-b*d
def total(v):
    s=Z
    for x in v:s=add(s,x)
    return s
def rank(M):
    # Eliminate over Q with integral rows and primitive normalization.
    pivots={}
    for row in M:
        a={j:y for i,(b,c)in enumerate(row) for j,y in ((2*i,b),(2*i+1,-c)) if y}
        b={j:y for i,(b,c)in enumerate(row) for j,y in ((2*i,c),(2*i+1,b-c)) if y}
        for v in (a,b):
            while v:
                j=min(v)
                if j not in pivots:
                    pivots[j]=v
                    break
                p=pivots[j]
                d=p[j];e=v[j]
                v={k:d*x for k,x in v.items()}
                for k,x in p.items():
                    val=v.get(k,0)-e*x
                    if val:v[k]=val
                    else:v.pop(k,None)
                g=gcd(*v.values())
                if g>1:v={k:x//g for k,x in v.items()}
    assert len(pivots)%2==0
    return len(pivots)//2
def layer(n,k):
    return [sum(1<<i for i in s)for s in combinations(range(n),k)]
def maps(a,d,repeat):
    # E^2 U and E U^2 on triples have a common omitted scalar 2.
    n=len(a)
    v=layer(n,d)
    h=1 if repeat==1 else 3
    coeff={}
    for I in combinations(range(n),h):
        if h==1:x=a[I[0]]
        elif repeat==2:x=total(mul(a[i],a[j])for i,j in combinations(I,2))
        else:x=total(a[i]for i in I)
        coeff[sum(1<<i for i in I)]=x
    return [[coeff.get(I^J,Z)for I in v]for J in layer(n,d+h)]
def cn(n,j):
    return comb(n,j) if 0<=j<=n else 0

def audit(a,channels=True,center=False):
    n=len(a);k=(n-3)//2
    counts=Counter(a)
    odd=[x for x,v in counts.items()if v%2]
    dim=prod(comb(s,s//2)-cn(s,s//2-1) for s in counts.values())
    exceptional=(len(odd)==3 and total(odd)==Z and
                 total(mul(x,y)for x,y in combinations(odd,2))==Z)
    row=dict(weights=a)
    if channels:
        assert 2*k+3==n
        z=counts[Z];s=n-z
        base=sum(comb(z,i)*max(0,cn(s,k-i)-cn(s,k-i+1))for i in range(z+1))
        assert comb(n,k)-rank(maps(a,k,1))==base
        u,v=maps(a,k,2),maps(a,k,3)
        joint=comb(n,k)-rank(u+v)
        assert joint==base+int(exceptional)*dim,(a,joint,base,dim)
        row.update(joint=joint,base=base,additional=joint-base)
    if center:
        m=(n+1)//2
        q=comb(n,m)-rank(maps(a,m,1)+maps([R]*n,m,1))
        assert q==(dim if n%2 or not odd else 0),(a,q,dim)
        row['middle']=q
    return row

def rational(a):
    n=len(a);m=n//2
    assert len(set(a))==n==2*m+1
    H={frozenset(J):Fraction(prod((a[i]-a[j])**2 for i,j in combinations(J,2)),
                          prod(a[i]-a[j] for i in J for j in range(n) if j!=i))
       for J in combinations(range(n),m+1)}
    count=0
    for J in combinations(range(n),m+2):
        for v in (0,1):
            assert sum(H[frozenset(J)-{j}]*a[j]**v for j in J)==0
    for I in combinations(range(n),m):
        J=set(range(n))-set(I)
        q=sum(H[frozenset(I)|{j}]for j in J)
        assert q
        for t in list(I)+[-101,-83,97]:
            x=a[t] if t>=0 and t<n else t
            if x in {a[j]for j in J}:continue
            assert sum(H[frozenset(I)|{j}]/(x-a[j])for j in J)==q*Fraction(
                prod(x-a[i] for i in I),prod(x-a[j]for j in J))
            count+=1
    return dict(sites=n,values=a,evaluations=count)
def main():
    if not __debug__:raise RuntimeError('assertions required')
    trials=[]
    for n in (3,4,5,6,7):
        num=0;exceptional=0;worst=0
        for a in combinations_with_replacement([Z,R,W,T,A],n):
            q=audit(a,channels=n%2==1,center=True)
            exceptional+=int(q.get('additional',0)>0)
            worst=max(worst,q['middle'])
            num+=1
        trials.append(dict(sites=n,checked=num,withExtra=exceptional,largestMiddle=worst))
    examples=[]
    for x in [[R,W,T,A,A],[R,W,T,A,B],[R,W,T]+[A]*4,
              [R,W,T]+[A]*6,[R,W,T,Z,Z,A,A],[(j,0)for j in range(9)]]:
        examples.append(audit(x,True,len(x)<=7))
    data=dict(patterns=trials,examples=examples,
              rationalChecks=[rational(list(range(-m,m+1)))for m in range(1,6)])
    p=Path(__file__).resolve().parent/'expected'/'pencil.json'
    s=json.dumps(data,sort_keys=True,indent=2)+'\n'
    assert p.read_text(encoding='utf-8')==s
    print('PASS',trials,[x['joint']for x in examples])
if __name__=='__main__':main()
