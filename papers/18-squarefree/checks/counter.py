"""Verify the counterexample to Yu L5 over Z[omega] using two exact methods.
No symbolic or numeric dependencies. Pairs (a,b) represent a+b*omega.
"""
import itertools as it
from collections import Counter
from functools import lru_cache
from math import factorial
from pathlib import Path
import json,sys
ZERO=(0,0)
ONE=(1,0)
W=(0,1)
W2=(-1,-1)
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def times(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c-b*d)
def val(x):return (x[0]+2*x[1])%7
EXP=([0,0,0,-1,-1,-1],)*2+([-1,-1,-1,0,0,0],)*2+([0,1,2,0,1,2],)*2
A=tuple(tuple([ONE,W,W2,ZERO][a] for a in r)for r in EXP)
def direct(rows,cols):
    cnt=[0,0,0]
    det=ZERO
    for t in it.permutations(cols):
        if any(EXP[i][j]<0 for i,j in zip(rows,t)):continue
        s=sum(EXP[i][j]for i,j in zip(rows,t))%3
        cnt[s]+=1
        inv=sum(x>y for i,x in enumerate(t)for y in t[i+1:])
        det=plus(det,times(((-1)**inv,0),[ONE,W,W2][s]))
    return (cnt[0]-cnt[2],cnt[1]-cnt[2]),det,cnt
@lru_cache(None)
def product(cols):
    # State indexed by the row set already used.
    if not cols:return {0:ONE}
    out={}
    j=cols[-1]
    for mask,w in product(cols[:-1]).items():
        for i in range(6):
            if mask>>i&1:continue
            t=mask|1<<i
            out[t]=plus(out.get(t,ZERO),times(w,A[i][j]))
    return {m:z for m,z in out.items()if z!=ZERO}
def ryser(rows,cols):
    v=0
    for h in range(1<<len(cols)):
        x=(-1)**(len(cols)-h.bit_count())
        for i in rows:x*=sum(val(A[i][j]) for k,j in enumerate(cols) if (h>>k)&1)
        v+=x
    return v%7
def small():
    assert times(W,W)==W2 and times(W,W2)==ONE
    assert val(W)**2%7==val(W2) and (val(W)**2+val(W)+1)%7==0
    t=r=p=modp=0
    counts=[];zeros=[]
    for k in range(1,7):
        q=Counter()
        hist=Counter()
        for rows in it.combinations(range(6),k):
            mask=sum(1<<i for i in rows)
            for cols in it.combinations(range(6),k):
                a,b,c=direct(rows,cols)
                assert a==product(cols).get(mask,ZERO) and ryser(rows,cols)==val(a)
                q['minors']+=1
                q['matching']+=int(sum(c)>0)
                q['determinant']+=int(b!=ZERO)
                q['permanent']+=int(a!=ZERO)
                q['overF7']+=int(val(a)!=0)
                hist[a]+=1
                if k>=5:zeros.append(dict(rows=[i+1 for i in rows],columns=[j+1 for j in cols],classes=c))
        if q['matching']:t=k
        if q['determinant']:r=k
        if q['permanent']:p=k
        if q['overF7']:modp=k
        counts.append(dict(order=k,**q,spectrum=[[a,b,num]for (a,b),num in sorted(hist.items())]))
    assert (t,r,p,modp)==(6,3,4,4)
    assert sum(x['minors'] for x in counts)==923
    assert [x['permanent']for x in counts]==[24,153,288,135,0,0]
    assert direct(range(4),(0,1,3,4))[0]==(4,0)
    assert direct((0,2,4),(0,1,3))[1]!=ZERO
    assert all(A[i][j]!=ZERO for i,j in enumerate((0,1,3,4,2,5)))
    assert not product((0,1,2)) and not product((3,4,5))
    assert 2*p<2*t-r and 2*p>=t
    return dict(exponents=EXP,ranks=dict(term=t,ordinary=r,permanent=p,permanentMod7=modp),
                counts=counts,largeMinors=zeros)
def binomial_sums():
    # Products over the qth roots can be computed in Z[x]/(x^q-1).
    # A uniform residue spectrum implies zero at any nontrivial qth root.
    checks=[]
    for q in range(3,19):
        a=[[0]*q for j in range(q+1)]
        a[0][0]=1
        for s in range(q):
            for k in range(s+1,0,-1):
                for j,v in enumerate(a[k-1]):a[k][(j+s)%q]+=v
        def mobius(n):
            ret=1;d=2
            while d*d<=n:
                if n%d==0:
                    n//=d
                    if n%d==0:return 0
                    ret=-ret
                d+=1
            return ret if n==1 else -ret
        # Ramanujan sums give the sum of squared values at ALL primitive roots.
        R=[sum(d*mobius(q//d) for d in range(1,q+1) if q%d==0 and j%d==0) for j in range(q)]
        assert all(sum(x*y*R[(i-j)%q]for i,x in enumerate(row)for j,y in enumerate(row))==0 for row in a[1:q])
        b=q-1
        checks.append(dict(t=b*q,r=b+1,p=b*(q-1),order=q,privatePermanent=str(factorial(q-1)**b)))
    return checks
def main():
    if not __debug__:raise RuntimeError('assertions required')
    r=dict(example=small(),rootFamilies=binomial_sums())
    raw=json.dumps(r,sort_keys=True,indent=2)+'\n'
    path=Path(__file__).resolve().parent/'expected'/'counter.json'
    assert path.read_text(encoding='utf-8')==raw
    print('PASS',r['example']['ranks'],[x['permanent']for x in r['example']['counts']],len(r['rootFamilies']),'root families')
if __name__=='__main__':main()
