"""Exact checks for anonymous cyclic substrings, modulo sums and the slot construction.

Every candidate ring in a displayed family is compared by direct histograms
of all window lengths, including the full length. No floating-point Fourier
calculations are used. Standard library only.
"""
from collections import Counter,defaultdict
from itertools import accumulate, product
from math import gcd
def rot(z, i, n):
    i %= n
    return (z >> i) | ((z & ((1 << i)-1)) << (n-i))


def necklaces(n):
    seen = set()
    out = []
    for x in range(1 << n):
        if x in seen:
            continue
        shifts = [rot(x,i,n) for i in range(n)]
        seen.update(shifts)
        out.append(x)
    return out





def windows(x):
    n=len(x)
    p=list(accumulate(x+x,initial=0))
    return tuple(tuple(sorted(p[i+k]-p[i] for i in range(n))) for k in range(1,n+1))


def gaps(x):
    a=[i for i,b in enumerate(x) if b]
    return tuple(v-u-1 for u,v in zip(a,a[1:]+[a[0]+len(x)])) if a else ()


def pairs(x):
    return tuple(sum(a*b for a,b in zip(x,x[j:]+x[:j])) for j in range(len(x)))


def moments(rec):
    d=[0]+[sum(v*v for v in r) for r in rec]
    return (d[1],)+tuple((d[i+1]-2*d[i]+d[i-1])//2 for i in range(1,len(rec)))


def gap_record(rec,m):
    """Invert the endpoint second difference over the integers."""
    n=len(rec)
    if not m:
        return ()
    hist=[Counter([0]*n)]+[Counter(r) for r in rec]
    ans=[[] for _ in range(m)]
    for length in range(1,n):
        # divide by (y-1)^2, from highest power down
        c=[hist[length+1][k]-2*hist[length][k]+hist[length-1][k] for k in range(m+1)]
        for k in range(m-1,0,-1):
            w=c[k+1]
            assert w>=0
            ans[k-1]+=[length-k]*w
            c[k+1]-=w
            c[k]+=2*w
            c[k-1]-=w
        assert not any(c)
    ans[-1]=[n-m]*m
    assert all(len(row)==m for row in ans)
    return tuple(map(tuple,ans))


def orbit(x):
    return {v[j:]+v[:j] for v in (x,x[::-1]) for j in range(len(x))}


def graph_check(g,h):
    m=len(g)
    T=sum(g)
    b=list(accumulate(g,initial=0))[:-1]
    C=Counter(((j-i)%m,(b[j]-b[i]+T*int(j<i))%h) for i in range(m) for j in range(m))
    return tuple(tuple(sorted(v for v in range(h) for _ in range(C[k,v]))) for k in range(m))


def mod_windows(grec,h):
    return tuple(tuple(sorted(v%h for v in z)) for z in grec)


def all_orbits(n,examples):
    recs=defaultdict(list)
    reduced={h:defaultdict(set) for h in [2,3,5,8]}
    masks=defaultdict(set)
    bypairs=defaultdict(set)
    cards=0
    seen=set()
    for x in necklaces(n):
        t=tuple(map(int,format(x,"0%db"%n)))
        if t in seen:
            continue
        orb=orbit(t)
        seen.update(orb)
        a=min(orb)
        rec=windows(a)
        g=gaps(a)
        grec=windows(g)
        assert gap_record(rec,len(g))==grec
        assert pairs(a)==moments(rec)
        if g:
            assert pairs(g)==moments(grec)
        ca=pairs(a)
        recs[rec].append(("".join(map(str,a)),len(orb)))
        bypairs[ca].add(rec)
        if n<=14:
            masks[ca].add(windows(tuple(bit for b in a for bit in (b,1-b))))
        for h,U in reduced.items():
            red=mod_windows(grec,h)
            if g and n<=12:
                assert graph_check(g,h)==((0,)*len(g),)+red[:-1]
            U[len(g),pairs(g),red].add(a)
        cards+=len(orb)
    assert cards==len(seen)==1<<n
    assert all(len(r)==1 for r in masks.values())
    bad=sum(sum(z for _,z in b) for b in recs.values() if len(b)>1)
    if bad and "first" not in examples:
        examples["first"]=next([s for s,k in row] for row in recs.values() if len(row)>1)
    for rec,row in recs.items():
        if len(row)>1 and gcd(n,sum(map(int,row[0][0])))==1 and "coprime" not in examples:
            examples["coprime"]=[s for s,k in row]
        if len(row)>=3 and "triple" not in examples:
            examples["triple"]=[s for s,k in row]
    return dict(n=n,words=cards,classes=sum(map(len,recs.values())),records=len(recs),
                ambiguous_words=bad,largest_classes=max(map(len,recs.values())),
                pair_records=len(bypairs),**{"reduced_"+str(h):len(z) for h,z in reduced.items()})


def factor(n):
    out=[]
    i=2
    while n>1:
        if n%i==0:
            a=0
            while n%i==0:
                n//=i
                a+=1
            out.append((i,a))
        i+=1
    return out


def digits(d):
    ((p,a),*rest)=factor(d)
    return list(product(range(1,a+1),*(range(b+1) for q,b in rest)))


def slots(d,r,mask):
    ((p,a),*rest)=factor(d)
    J=digits(d)
    w=[]
    for i in range(len(J)):
        for j in range(3**r):
            w.append(sum(int((j//3**k)%3>=2-((mask>>(i*r+k))&1)) for k in range(r))%p)
    out=[]
    for b in range(d):
        for i,(level,*levels) in enumerate(J):
            dig=[(b//q**(l-1))%q for (q,e),l in zip(rest,levels) if l]
            for c in w[i*3**r:(i+1)*3**r]:
                x=int(all(v<p for v in dig) and (b//p**(level-1))%p==(c+sum(dig))%p)
                out.extend((x,1-x))
        out.extend((1,1,1,0,0,0,0))
    return tuple(out)


def coprime(r,mask):
    w=()
    for k in range(r):
        u=(1,0) if (mask>>k)&1 else (0,1)
        w=u+tuple(j for b in w for j in (b,)+u)
    return w+(0,)


def family(d,r):
    K=len(digits(d)) if d>1 else 1
    M=1<<(r*K)
    words=[slots(d,r,i) if d>1 else coprime(r,i) for i in range(M)]
    assert len(set(words))==M
    n=len(words[0])
    m=sum(words[0])
    assert gcd(n,m)==d
    assert n==(d*(2*K*3**r+7) if d>1 else 3**r)
    rec=windows(words[0])
    assert all(windows(z)==rec for z in words[1:])
    def code(z):
        return "".join(map(str,z))
    classes={min(orbit(code(z))) for z in words}
    assert len(classes)==M if d>1 else 4*len(classes)>=M
    return dict(d=d,r=r,intervals=K,n=n,ones=m,words=M,classes=len(classes))


def run():
    examples={}
    small=[all_orbits(n,examples) for n in range(1,17)]
    tests=[(1,2),(1,3),(1,4),(2,1),(2,2),(3,2),(4,2),(6,1),(6,2),(8,1),(9,1),(12,1),(15,1),(18,1),(30,1)]
    fam=[family(d,r) for d,r in tests]
    examples["slots_d2_r2"]=["".join(map(str,slots(2,2,i))) for i in range(4)]
    assert all(row["pair_records"]<=row["records"]<=row["classes"] for row in small)
    return dict(small=small,families=fam,examples=examples)


if __name__=="__main__":
    import json
    print(json.dumps(run(),indent=2))
