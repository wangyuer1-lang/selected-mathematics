"""All trace and subtrace pairs for primitive cubics.
This file handles the analytic boundary, prepares the input table for
CubicCoverage.java and verifies the small exceptions by direct enumeration.
"""
from collections import defaultdict, Counter
from math import gcd, prod
from pathlib import Path
from functools import lru_cache
from cubics import primes,threshold,cutoff,CAP,minorant,arithmetic,full_order,factors,pack,digits
import sys,json
if not __debug__:raise RuntimeError("Assertions must be enabled.")
BASE=Path(__file__).resolve().parent
def passed(q,v):
    a,b,_=threshold(v)
    return ((q-2)*b)**2>q*(7*a)**2

def fields_all():
    cutoff()
    counts=Counter()
    pending=[]
    for p in primes(CAP):
        q=p;d=1
        while q<=CAP:
            counts['total']+=1
            if passed(q,minorant(q**3-1)):
                counts['early']+=1
            else:
                f=factors(q-1)
                g=factors(q*q+q+1)
                if passed(q,tuple(sorted(set(f+g)))):
                    counts['exact']+=1
                else:
                    pending.append((q,p,d,f,g))
                    counts['explicit']+=1
            d+=1;q*=p
    return dict(counts),sorted(pending)

def ground(q,p,d,f):
    if d==1:return 0,arithmetic(p,d,0)
    for B in range(1,q):
        A=arithmetic(p,d,B)
        if full_order(p,q-1,f,A[2],1):return B,A
    raise ValueError((q,'ground'))

def triples(A,t,u,n):
    add,neg,mul=A
    a,b,c=neg(u),t,n # X^3 = c + a X + b X^2
    def times(l,r):
        v=[0]*5
        for i,x in enumerate(l):
            for j,y in enumerate(r):
                v[i+j]=add(v[i+j],mul(x,y))
        for i in (4,3):
            if v[i]:
                for j,w in enumerate((c,a,b)):
                    v[i-3+j]=add(v[i-3+j],mul(v[i],w))
        return tuple(v[:3])
    return times
def seed(spec):
    q,p,d,f,g=spec
    h=tuple(sorted(set(f+g)))
    B,A=ground(q,p,d,f)
    add,neg,mul=A
    if p==3:t,u=0,neg(1)
    elif p==2 and d%2:t,u=1,0
    else:t,u=neg(1),1
    # Try two-coefficient families first, and back off if necessary.
    def pairs():
        yield t,u
        for x in range(q):
            for y in range(q):
                if (x,y)!=(t,u):yield x,y
    for j,k in pairs():
        for n in range(1,q):
            if not full_order(n,q-1,f,mul,1):continue
            if full_order((0,1,0),q**3-1,h,triples(A,j,k,n),(1,0,0)):
                return [q,p,d,B,j,k,n,list(f),list(g)]
    raise ValueError(('seed',q))

def csvtable(s):
    def line(row):
        return ','.join([str(j)for j in row[:7]]+[' '.join(map(str,a))for a in row[7:]])
    return 'Q,p,d,B,trace,subtrace,norm,base_primes,projective_primes\n'+'\n'.join(line(r)for r in s)+'\n'

def exact(row):
    # This pass uses the matrix of multiplication by w, independently
    # of the trace recurrences and projective compression in Java.
    q,p,d,B,t,u,v,f,g=row
    add,neg,mul=arithmetic(p,d,B)
    assert q<=192
    C=[[add(a,b)for b in range(q)]for a in range(q)]
    D=[[mul(a,b)for b in range(q)]for a in range(q)]
    negs=[neg(i)for i in range(q)]
    N=D[v];T=D[t];U=D[neg(u)]
    counts=[0]*(q*q)
    M=q**3-1
    a,b,c=1,0,0
    for i in range(M):
        # columns are w, X*w, X^2*w
        a1,b1,c1=N[c],C[a][U[c]],C[b][T[c]]
        if gcd(i,M)==1:
            a2,b2,c2=N[c1],C[a1][U[c1]],C[b1][T[c1]]
            z=C[C[a][b1]][c2]
            e=C[C[D[a][b1]][D[b1][c2]]][D[c2][a]]
            j=C[C[D[a1][b]][D[b2][c1]]][D[a2][c]]
            w=C[e][negs[j]]
            counts[z*q+w]+=1
        a,b,c=a1,b1,c1
    phi=M
    for r in set(f+g):phi=phi//r*(r-1)
    assert (a,b,c)==(1,0,0) and sum(counts)==phi
    assert all(t%3==0 for t in counts)
    def permitted(x,y):
        if x==y==0:return False
        if p!=3 and D[x][x]==D[3%p][y] and q%3==2:return False
        if p==3:
            squares={D[a][a]for a in range(q)}
            if x==0:return negs[y]in squares
            if y in [0,D[x][x]]:return negs[x]not in squares
        return True
    exc=[]
    for x in range(q):
        for y in range(q):
            if permitted(x,y):
                if not counts[x*q+y]:exc.append([x,y])
            else:assert not counts[x*q+y]
    return exc,[n//3 for n in counts]

def valid_seed(row,spec):
    q,p,d,B,t,u,v,f,g=row
    assert (q,p,d,tuple(f),tuple(g))==spec
    assert all(0<=x<q for x in (B,t,u,v)) and (d>1 or B==0)
    A=arithmetic(p,d,B)
    assert full_order(v,q-1,f,A[2],1)
    assert full_order((0,1,0),q**3-1,set(f+g),triples(A,t,u,v),(1,0,0))

def readseeds(path):
    rows=[]
    for line in path.read_text(encoding='utf8').splitlines()[1:]:
        a=line.split(',')
        rows.append([*map(int,a[:7]),*[list(map(int,r.split()))for r in a[7:]]])
    assert csvtable(rows)==path.read_text(encoding='utf8')
    return rows

def bad_for_normal(row,x,y):
    q,p,d,B=row[:4]
    add,neg,mul=arithmetic(p,d,B)
    return x==0 or mul(x,x)==mul(3%p,y)

def complete_trace_zero(row,j):
    # A separate constructive check for a normalized (0,nu^j).
    # Test the cubic quotient itself, then visit all scale exponents.
    from cubics import power
    q,p,d,B,t,u,nu,f,g=row
    assert j in (0,1) and p>3
    A=arithmetic(p,d,B);mul=A[2]
    v=1 if j==0 else nu
    X=(0,1,0);I=(1,0,0);M=q**3-1
    pending=list(range(q-1))
    solved=[]
    n=1
    for e in range(1,q):
        n=mul(n,nu)
        if q%3==1 and e%3==0:continue
        T=triples(A,0,v,n)
        if power(X,M,T,I)!=I or power(X,q,T,I)==X:continue
        if any(power(X,M//r,T,I)==I for r in g):continue
        assert power(X,q*q+q+1,T,I)==(n,0,0)
        keep=[k for k in pending if gcd(e+3*k,q-1)!=1]
        if len(keep)!=len(pending):solved.append(e)
        if not keep:return [q,j,solved]
        pending=keep
    raise ArithmeticError((q,j,'unresolved',len(pending)))

def inspect_coverage(rows,counts):
    data=(BASE/'expected'/'cubic_coverage.csv').read_text(encoding='utf8').splitlines()
    assert data[0]=='Q,classes,steps,residual,indices'and len(data)==1+len(rows)
    classes=steps=proved=0
    missed=[]
    extras=[]
    residual=0
    for row,line in zip(rows,data[1:]):
        q,p,d=row[:3]
        Q,j,n,left,w=line.split(',')
        A,N,U=int(j),int(n),int(left)
        expected=q+(1 if p in (2,3) else 2)-int(p!=3 and q%3==2)
        assert int(Q)==q and A==expected and 1<=N<=min(600*q,q*q+q+1)
        assert U==len(w.split())
        if U:missed.append(q)
        if q>121:
            for b in w.split():extras.append(complete_trace_zero(row,int(b)-q))
        residual+=U
        classes+=A;steps+=N;proved+=int(q>121)
    return dict(fields=counts,classes=classes,steps=steps,large=proved,
                residual_classes=residual,residual_fields=missed,extra_cubics=extras)

def compact(row,exc):
    q,p,d,B,t,u,v,f,g=row
    mul=arithmetic(p,d,B)[2]
    from cubics import power
    step=prod(l for l in f if l!=3)
    w=power(v,step,mul,1)
    reps=[]
    pool=set(map(tuple,exc))
    while pool:
        x,y=min(pool)
        reps.append([x,y])
        for j in range(d):
            r=1
            for i in range((q-1)//step):
                a,b=mul(r,x),mul(mul(r,r),y)
                assert [a,b] in exc
                pool.discard((a,b))
                r=mul(r,w)
            assert r==1
            x=power(x,p,mul,1);y=power(y,p,mul,1)
    return reps

def check_small_cover(rows,cert):
    lines=(BASE/'expected/cubic_coverage.csv').read_text(encoding='utf8').splitlines()[1:]
    for row,line in zip(rows,lines):
        q,p,d,B,t,u,v,f,g=row
        if q>121:break
        mul=arithmetic(p,d,B)[2]
        z=1
        log={}
        for i in range(q-1):
            log[z]=i
            z=mul(z,v)
        assert len(log)==q-1 and z==1
        powers=list(log)
        expected=set()
        for x,y in cert['enumeration'][str(q)]['exceptions']:
            if x:
                b=powers[(log[y]-2*log[x])%(q-1)] if y else 0
            else:b=q+(0 if p==2 else log[y]%2)
            expected.add(b)
        assert expected==set(map(int,line.split(',')[4].split())),q

def certificates(rows):
    out={}
    total=normal=0
    for row in rows:
        q,p,d,B=row[:4]
        if q>121:break
        exc,counts=exact(row)
        z=sum(not bad_for_normal(row,x,y) for x,y in exc)
        normal+=z;total+=len(exc)
        out[str(q)]=dict(p=p,d=d,B=B,exceptions=exc,representatives=compact(row,exc),normal=z,
                         nonempty=sum(a!=0 for a in counts),polynomials=sum(counts))
        if q<=37:out[str(q)]['counts']=counts
    assert total==254 and normal==225
    assert sum(len(a['representatives'])for a in out.values())==60
    return dict(total=total,normal=normal,enumeration=out)

def run(python_only=False):
    import subprocess

    counts,pending=fields_all()
    seeds=BASE/'expected'/'cubic_seeds.csv'
    rows=readseeds(seeds)
    assert len(rows)==len(pending)
    for row,spec in zip(rows,pending):valid_seed(row,spec)
    print('Field sieve and primitive seeds verified:',counts,flush=True)
    cert=certificates(rows)
    print('Additional failures through Q=121:',cert['total'],
          'remaining after imposing normality:',cert['normal'],flush=True)
    if not python_only:
        import tempfile,shutil
        with tempfile.TemporaryDirectory() as root:
            tmp=Path(root)
            shutil.copyfile(BASE/'CubicCoverage.java',tmp/'CubicCoverage.java')
            for f in ['cubic_seeds.csv','cubic_coverage.csv']:
                shutil.copyfile(BASE/'expected'/f,tmp/f)
            subprocess.run(['java','-Xmx420m','-XX:ActiveProcessorCount=1','CubicCoverage.java'],cwd=tmp,check=True)
    summary=inspect_coverage(rows,counts)
    check_small_cover(rows,cert)
    result=dict(summary=summary,exceptions=cert)
    path=BASE/'expected'/'all_cubics.json'
    assert result==json.loads(path.read_text(encoding='utf-8'))
    for e in cert['enumeration'].values():
        assert [e['p']-1,1] not in e['exceptions']
    print('Fixed pair (-1, 1) checked against the full exception list.')
    print('PASS.' if not python_only else 'Python checks only. Projective search not repeated.',summary)

if __name__=='__main__':
    run('--python-only' in sys.argv)
