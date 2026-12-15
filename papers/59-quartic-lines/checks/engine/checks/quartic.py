"""Degree-four line and translate problems. Integer-only analytic reduction
and input generation for QuarticLines.java. See quartic.py --python-only.
"""
from pathlib import Path
from math import gcd,isqrt,prod
from collections import Counter
from cubics import primes,threshold,minorant,arithmetic,power,full_order
import sys,json
if not __debug__:raise RuntimeError('Enable assertions.')
BASE=Path(__file__).resolve().parents[1]
CAP=1210000
PR=primes(CAP)
U=10**6

def cutoff():
    for s in range(1,156):
        a,b,k=threshold(tuple(PR[:s]))
        r=9*a*a//(b*b)
        if s<=18:assert r<=CAP
        else:assert r**4<=prod(PR[:s])
    assert prod(PR[:156])>(3*2**156)**8 and PR[156]>256

def factors(n):
    out=[]
    assert 0<n<=CAP**2+1
    for a in PR:
        if a*a>n:break
        if n%a==0:
            out.append(a)
            while n%a==0:n//=a
    if n>1:out.append(n)
    return out

def geometric(q,l):
    if (q+1)%l==0:return 2*(q+1)//l
    if (q-1)%l==0:return 4*(q-1)//l
    assert (q*q+1)%l==0
    return isqrt(2*((q*q+1)//l))

def refined(q,A,B):
    # A = primes from q+1 and q^2+1. B = odd primes from q-1.
    # All bounds and costs are scaled by U*R. Upward round sqrt(q).
    R=prod(A)*prod(B)
    t=isqrt(q*U**2-1)+1
    E,D=3*t,2*t+U
    tab={}
    best=None
    for i in range(min(4,len(A))+1):
        for j in range(min(4-i,len(B))+1):
            H=A[:i]+B[:j]
            Z=R//prod(H)*prod(l-1 for l in H)
            we=2**i;w=we*2**j
            C=(w-we)*E+(we-1)*D
            if q*U<=C:continue
            N=Z*(q*U-C)
            tab[i,j]=(N,Z*(C+D),Z*w*E)
            cost=0
            for l in A[i:]+B[j:]:
                x=geometric(q,l)*U*R
                for r in range(i+1):
                    for s in range(j+1):
                        b,y,z=tab[r,s]
                        v=b+(l-1)*(y if l in A else z)
                        assert v%l==0
                        x=min(x,v//l)
                cost+=x
                if cost>=N:break
            if cost<N:
                ans=((N-cost)//R,i,j)
                best=ans if best==None else max(best,ans)
    return best

def fields():
    cutoff()
    counts=Counter()
    out=[]
    for p in PR:
        q=p;d=1
        while q<=CAP:
            counts['fields']+=1
            a,b,_=threshold(minorant(q**4-1))
            if q*b*b>9*a*a:
                counts['minorant']+=1
            else:
                f=factors(q-1)
                g=factors(q+1)
                h=factors(q*q+1)
                A=sorted(set(g+h));B=sorted(set(f)-set(A))
                a,b,_=threshold(tuple(sorted(A+B)))
                if q*b*b>9*a*a:counts['standard']+=1
                elif refined(q,A,B):counts['refined']+=1
                else:
                    out.append((q,p,d,f,g,h))
                    counts['projective']+=1
            d+=1;q*=p
    return dict(counts),sorted(out)

def quadratic(ops,u,v):
    # Y^2 = u + vY
    add,neg,mul=ops
    def plus(a,b):return add(a[0],b[0]),add(a[1],b[1])
    def negative(a):return neg(a[0]),neg(a[1])
    def times(a,b):
        s=mul(a[1],b[1])
        return (add(mul(a[0],b[0]),mul(s,u)),
                add(add(mul(a[0],b[1]),mul(a[1],b[0])),mul(s,v)))
    return plus,negative,times
def primitive_base(q,p,d,f):
    if d==1:
        ops=arithmetic(p,1,0)
        r=next(x for x in range(1,q) if full_order(x,q-1,f,ops[2],1))
        return 0,r,ops
    for F in range(1,q):
        ops=arithmetic(p,d,F)
        if full_order(p,q-1,f,ops[2],1):return F,p,ops
    raise RuntimeError(q)

def seed(row):
    q,p,d,f,g,h=row
    F,r,ops=primitive_base(q,p,d,f)
    one=(1,0);zero=(0,0);y=(0,1)
    u=ops[1](r)
    for v in range(1,q):
        sq=quadratic(ops,u,v)
        if not full_order(y,q*q-1,sorted(set(f+g)),sq[2],one):continue
        # An irreducible quadratic over the quadratic field.
        # Odd: Z^2 = Y. Even: Z^2 = Z+Y and trace(v)=1.
        if p==2:
            trace=0;w=v
            for _ in range(d):
                trace=ops[0](trace,w);w=ops[2](w,w)
            if trace!=1:continue
        big=quadratic(sq,y,one if p==2 else zero)
        n=q*q+1
        def large(c):
            return all(power((one,c),n//l,big[2],(one,zero))[1]!=zero for l in h)
        # 1+cZ generates modulo F_(q^2)^*.
        for b in range(q):
            for a in range(0 if b else 1,q):
                if large((a,b)):
                    return (q,p,d,F,u,v,a,b,f,g,h)
    # In the even case a prescribed norm could be restrictive.
    raise RuntimeError(('seed',row))
def csvtable(rows):
    out=['q,p,d,F,u,v,a,b,qminus,qplus,qsquareplus']
    for r in rows:out.append(','.join([str(a)for a in r[:8]]+[' '.join(map(str,f)) for f in r[8:]]))
    return '\n'.join(out)+'\n'

LINE=[2,3,4,5,7,8,9,11,13,17,19,23,25,27,29,31,37,41,43,47,73]
TRANSLATE=[3,5,7,11,13,17,19,23,25,29,31,41,43]

def raw_witness(seed_row,spec,translate):
    # Convert the covering labels back into an actual affine line.
    q,p,d,F0,u,v,a,b,f,g,h=seed_row
    kind,i,s,*targets=map(int,spec.split())
    primes=sorted(set(f+g+h))
    assert 0<=s<=q and len(primes)==len(targets)
    field=arithmetic(p,d,F0)
    E=quadratic(field,u,v)
    z=(0,0);e=(1,0);gamma=(0,1)
    plus,neg,mul=quadratic(E,gamma,e if p==2 else z)
    one=(e,z)
    M=q**4-1
    def power4(x,n):return power(x,n,mul,one)
    def inv(x):
        assert x!=(z,z)
        return power4(x,M-1)
    def pack4(x):return list(x[0]+x[1])
    def scalar(t):return ((t,0),z)
    xi=(e,(a,b))
    R=field[1](u)
    if p==2:
        assert kind==0
        theta=((0,i),e);c=one
    else:
        w=(z,power(gamma,i,E[2],e))
        if kind==0:theta=w;c=one
        else:
            assert kind==1
            c=plus(one,neg(w))
            kappa=(power(gamma,(q+1)//2,E[2],e),z)
            theta=mul(mul(kappa,plus(one,w)),inv(c))
    if s==q:
        den=c
    else:
        raw=plus(theta,scalar(s))
        den=mul(c,raw);theta=inv(raw)
    assert power4(theta,q*q)!=theta
    def logs(x,l):
        y=power4(x,M//l)
        if l in f or l in g:root=(power(gamma,(q*q-1)//l,E[2],e),z)
        else:root=power4(xi,M//l)
        assert root!=one and power4(root,l)==one
        r=one
        for j in range(l):
            if r==y:return j
            r=mul(r,root)
        raise AssertionError((q,x,l))
    if translate:base=scalar(R)
    else:
        def generator():
            for code in range(q*q,q**4):
                x=((code%q,code//q%q),(code//(q*q)%q,code//(q**3)))
                if full_order(x,M,primes,mul,one):return x
        base=generator()
        assert base is not None
    shift=0;modulus=1
    for l,t in zip(primes,targets):
        v=logs(den,l)
        if translate and (l in g or l in h):
            assert v==t
            continue
        a=logs(base,l)
        assert 0<a<l
        shift+=((v-t-a*shift)*pow(a*modulus,-1,l)%l)*modulus
        modulus*=l
        assert (v-a*shift)%l==t
    D=power4(base,shift)
    H=mul(D,theta)
    if translate:
        assert D[1]==z and D[0][1]==0
        D=one
    hit=[]
    for j in range(q):
        x=plus(H,mul(D,scalar(j)))
        assert x!=(z,z) and power4(x,M)==one
        bad=next(l for l in primes if power4(x,M//l)==one)
        hit.append(bad)
    return dict(start=pack4(H),step=pack4(D),first_failing_prime=hit)

def inspect(seeds,counts,log):
    import csv
    with open(log,encoding='utf8',newline='')as fp:checks=list(csv.reader(fp))
    assert checks[0]==['q','universal','local','min_bound','sum_bounds','punctures',
                       'exact','line_obstruction','translate_obstruction']
    assert len(seeds)==621 and len(checks)==1+len(seeds)
    direct={}
    for r in (BASE/'results'/'quartic_affine.csv').read_text(encoding='utf8').splitlines()[1:]:
        q,poly,n,l,t=map(int,r.split(',')[:5])
        assert q not in direct and n==q*(q+1)
        direct[q]=(l,t)
    assert len(direct)==60
    partial=0
    obs={'L':{},'T':{}}
    all_stats=Counter()
    maxima=Counter()
    for u,r in zip(seeds,checks[1:]):
        q,p=u[:2]
        assert q==int(r[0]) and len(r)==9
        full,local,lower,total,used,ex=map(int,r[1:7])
        length=q if p==2 else (q+1)//2
        assert full+local<=length
        assert 0<=ex<=used<=local*(q+1)
        assert 0<=local<=used and 0<=full
        assert (local==0)==(lower>0)
        assert r[8]=='-' or r[7]!='-'
        if r[8]=='-':assert full+local==length
        else:partial+=length-full-local
        if q<200:
            assert (r[7]!='-',r[8]!='-')==tuple(bool(i)for i in direct[q])
        else:assert r[7]==r[8]=='-' and ex==0
        for k,i in zip(('L','T'),(7,8)):
            if r[i]!='-':obs[k][str(q)]=raw_witness(u,r[i],k=='T')
        all_stats.update(universal=full,local=local,projective_scans=full+local,
                         punctures=used,exact=ex,complete_fields=int(local==0))
        if q>=200:all_stats.update(large_universal=full,large_local=local,large_punctures=used)
        maxima['extension_exponent']=max(maxima['extension_exponent'],u[2])
        maxima['nonlinear_field']=max(maxima['nonlinear_field'],q if u[2]>1 else 0)
        maxima['even_q']=max(maxima['even_q'],q if p==2 else 0)
        maxima['nprimes']=max(maxima['nprimes'],len(set(u[8]+u[9]+u[10])))
        maxima['prime_col']=max(maxima['prime_col'],max(u[10]))
        assert u[6]>0 and u[7]==0
    assert list(map(int,obs['L']))==LINE and list(map(int,obs['T']))==TRANSLATE
    assert partial==107 and seeds[-1][0]==53087 and checks[-1][3]=='2579'
    assert dict(all_stats)==dict(universal=1169450,local=190830,projective_scans=1360280,
        punctures=464382708,exact=22,complete_fields=370,large_universal=1168742,
        large_local=188949,large_punctures=464264016)
    return dict(cap=CAP,sieve=counts,scans=dict(all_stats),stopped=partial,
                maxima=dict(maxima),line_exceptions=LINE,translate_exceptions=TRANSLATE,
                tower_basis=['1','Y','Z','YZ'],certificates=obs)
def run():
    import subprocess
    write='--write' in sys.argv
    py='--python-only' in sys.argv
    small='--small' in sys.argv
    assert not (write and (py or small))
    counts,inputs=fields()
    assert counts==dict(fields=93869,projective=621,refined=1128,minorant=90440,standard=1680)
    seeds=[seed(r) for r in inputs]
    path=BASE/'results'/'quartic_seeds.csv'
    if write:path.write_text(csvtable(seeds),encoding='utf8')
    else:assert path.read_text(encoding='utf8')==csvtable(seeds)
    print('Seed and sieve check complete',counts,flush=True)
    if not py:
        for program,memory in [('QuarticAudit',420),('QuarticLines',3200)]:
            if small and program=='QuarticLines':continue
            cmd=['java','-Xmx%dm'%memory,'-XX:ActiveProcessorCount=1','checks/'+program+'.java']
            if write:cmd+=['--write']
            subprocess.run(cmd,cwd=BASE,check=True)
    data=inspect(seeds,counts,BASE/'results'/'quartic_lines.csv')
    path=BASE/'results'/'quartic.json'
    if write:path.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    else:assert data==json.loads(path.read_text(encoding='utf8'))
    subprocess.run([sys.executable,'-B','checks/quartic_audit.py'],cwd=BASE,check=True)
    print('PASS. Scans:',data['scans'])
    if py or small:print('Stored projective log checked, full Java scan NOT repeated.')
    if py:print('Affine Java enumeration NOT repeated.')
if __name__=='__main__':run()
