"""Exact fibre counts for sign-only Walsh observations.
No linear group library or approximate arithmetic is needed.
Positions are ordered 0,...,N-1. A bit records a negative entry.
At a zero Walsh coefficient the ordinary sign convention is +1.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb
from random import Random

def walsh(values):
    a=list(values)
    stride=1
    while stride<len(a):
        for i in range(0,len(a),2*stride):
            for j in range(i,i+stride):
                u,v=a[j],a[j+stride]
                a[j],a[j+stride]=u+v,u-v
        stride*=2
    return tuple(a)

def require(ok,info):
    if not ok:
        raise ArithmeticError(info)



@lru_cache(maxsize=24000)
def refine(n,mask):
    # Zero is its own color. Every later color is invariant under transport by GL.
    labels=tuple([-1]+[(mask>>i)&1 for i in range(1,n)])
    profiles=[]
    while True:
        codes=[]
        for i in range(n):
            # Label pairs on all ordered decompositions i=j+(i+j) over F_2.
            codes.append((labels[i],tuple(sorted((labels[j],labels[i^j]) for j in range(n)))))
        order=sorted(set(codes))
        ids={a:k for k,a in enumerate(order)}
        new=tuple(ids[a] for a in codes)
        profiles.append(hash(tuple(sorted(codes))))  # collisions can only slow the exact test
        if len(order)==len(set(labels)) or len(profiles)==4:
            # This is only a filter. Passing it is never used as an isomorphism test.
            return tuple(profiles),new
        labels=new


def isomorphic(n,a,b):
    if a==b:
        return True
    sig,L=refine(n,a)
    sig2,R=refine(n,b)
    if sig!=sig2:
        return False
    # In each extension pick a new independent generator. Each old span element
    # already has an assigned image. The images of the entire new coset are forced.
    by_label=defaultdict(list)
    for i,c in enumerate(R):
        by_label[c].append(i)
    priorities=sorted(range(1,n),key=lambda i:len(by_label[L[i]]))
    def extend(U,V):
        if len(U)==n:
            return all(((a>>i)&1)==((b>>j)&1) for i,j in zip(U,V))
        x=next(i for i in priorities if i not in U)
        X=[i^x for i in U]
        colors=[L[i] for i in X]
        for y in by_label[L[x]]:
            if y in V:
                continue
            if all(R[i^y]==t for i,t in zip(V,colors)):
                if extend(U+X,V+[i^y for i in V]):
                    return True
        return False
    return extend([0],[0])


def orbit_table(n):
    """All orbits on {1,...,n-1}, by adding one point. Compute masses via deletions."""
    low=[{0:1}]
    for k in range(1,n//2):
        bags=defaultdict(list)
        mass=Counter()
        for a,size in low[-1].items():
            for j in range(1,n):
                if (a>>j)&1:
                    continue
                v=a|(1<<j)
                bucket=bags[refine(n,v)[0]]
                rep=next((t for t in bucket if isomorphic(n,v,t)),None)
                if rep is None:
                    rep=v
                    bucket.append(v)
                mass[rep]+=size
        require(all(x%k==0 for x in mass.values()),("orbit incidence",n,k))
        low.append({v:x//k for v,x in mass.items()})
        require(sum(low[k].values())==comb(n-1,k),("missing orbits",n,k))
    whole=(1<<n)-2
    return low+[{whole^t:w for t,w in rows.items()} for rows in reversed(low)]


def classify(n,table):
    lookup=defaultdict(list)
    for layer in table:
        for v in layer:
            if v.bit_count()>=n//2:
                continue
            lookup[refine(n,v)[0]].append(v)
    def rep(w):
        v=w&~1
        other=0
        if v.bit_count()>=n//2:
            other=(1<<n)-2
            v^=other
        for t in lookup[refine(n,v)[0]]:
            if isomorphic(n,v,t):
                return (t^other)|(w&1)
        raise ArithmeticError(("no output orbit",v))
    return rep


def word(n,mask,first):
    return [first]+[1-2*((mask>>i)&1) for i in range(1,n)]


def sign_mask(n,mask,first):
    return sum(1<<i for i,t in enumerate(walsh(word(n,mask,first))) if t<0)


def compute(n,manual=False):
    table=orbit_table(n)
    rep=classify(n,table)
    size={v:m for L in table for v,m in L.items()}
    require(sum(size.values())==2**(n-1),("GL coverage",n))
    weights={j:Counter() for j in (0,1,-1)}
    for v,m in size.items():
        for j in (0,1,-1):
            transform=walsh(word(n,v,j))
            key=rep(sum(1<<i for i,t in enumerate(transform) if t<0))
            weights[j][key]+=m
    total=weights[1]+weights[-1]
    data=[]
    keys=('zero','plus','minus','free')
    expected=2**(n-1)
    for name,group in zip(keys,[weights[0],weights[1],weights[-1],total]):
        hist=Counter()
        for t,mass in group.items():
            # On one GL output orbit all fibre sizes are equal, by equivariance.
            s=size[t&~1]
            require(mass%s==0,("fibre mass",n,name,t))
            hist[mass//s]+=s
        inputs=expected*(2 if name=='free' else 1)
        require(sum(k*v for k,v in hist.items())==inputs,("total",n,name))
        if manual:
            # Check separately by a direct sum with no orbit reduction or fast transform.
            signs=[[(-1)**((i&t).bit_count()%2) for i in range(n)] for t in range(n)]
            ctr=Counter()
            for j in {'zero':[0],'plus':[1],'minus':[-1],'free':[1,-1]}[name]:
                for m in range(expected):
                    w=word(n,m<<1,j)
                    y=tuple(sum(a*b for a,b in zip(row,w))>=0 for row in signs)
                    ctr[y]+=1
            require(Counter(ctr.values())==hist,("direct mismatch",n,name))
        data.append({"N":n,"first":name,"inputs":inputs,"outputs":sum(hist.values()),
                     "unique_inputs":hist[1],"largest_fibre":max(hist),
                     "output_fibre_counts":dict(sorted(hist.items()))})
    info={"nonzero_position_orbits":len(size),"orbits_by_weight":list(map(len,table)),"laws":data}
    if n==32:
        # Data from the addendum to MathOverflow 512654. Negative subset as a bit mask.
        mask=0x37e4ae86
        y=sign_mask(n,mask,0)
        require(sign_mask(n,mask^(1<<2)^(1<<27),0)==y,"specified two-flip example")
        t=rep(y)
        f=weights[0][t]//size[t&~1]
        info["punctured_example"]={"mask":hex(mask),"negative_output":hex(y),
                     "outputs_in_orbit":size[t&~1],"fibre":f}
    return info


def split_check32():
    """Independent count of the specified punctured fibre, by two halves.
    On the first half the Walsh coefficients U are odd and on the second V are even.
    The two output halves are U+V and U-V, which cannot vanish.
    """
    x=0x37e4ae86
    want=sign_mask(32,x,0)
    pos=[1-2*((want>>i)&1) for i in range(32)]
    equal=[i for i in range(16) if pos[i]==pos[i+16]]
    opposite=[i for i in range(16) if pos[i]!=pos[i+16]]
    # Direct dot products provide an independent check of the Walsh convention.
    signs=[[1-2*((i&t).bit_count()&1) for i in range(16)] for t in range(16)]
    def dot_products(m,first):
        z=word(16,m,first)
        return [sum(a*b for a,b in zip(t,z)) for t in signs]
    left=[]
    right=[]
    for m in range(0,2**16,2):
        u=dot_products(m,0)
        if all(pos[i]*u[i]>0 for i in equal):
            left.append((m,u))
    for m in range(2**16):
        v=dot_products(m,1-2*(m&1))
        if all(pos[i]*v[i]>0 for i in opposite):
            right.append((m,v))
    found=[]
    for m,u in left:
        for k,v in right:
            if all(abs(u[i])>abs(v[i]) for i in equal) and all(abs(u[i])<abs(v[i]) for i in opposite):
                t=m+(k<<16)
                require(sign_mask(32,t,0)==want,("butterfly sign",t))
                found.append(t)
    return {"first_half_candidates":len(left),"second_half_candidates":len(right),
            "fibre":len(found),"input_masks":list(map(hex,sorted(found))),
            "distances_from_example":dict(sorted(Counter((t^x).bit_count() for t in found).items()))}


def random_roundtrips():
    rng=Random(512654)
    trials=[]
    for d,times in ((5,128),(8,128),(12,64),(16,8)):
        n=2**d
        correct=zero=den=l1=base=0
        for _ in range(times):
            x=[2*rng.getrandbits(1)-1 for i in range(n)]
            z=walsh(x)
            s=[1 if v>=0 else -1 for v in z]
            y=walsh(s)
            b=walsh([2*rng.getrandbits(1)-1 for i in range(n)])
            l1+=sum(map(abs,y))
            base+=sum(map(abs,b))
            correct+=sum((a>=0)==(b>0) for a,b in zip(y,x))
            zero+=z.count(0)
            den+=n
        trials.append({"N":n,"trials":times,"zeros":zero,"signs":den,"correct":correct,
            "agreement":f"{correct/den:.6f}","true_score":f"{l1/(den*n**.5):.6f}",
            "unrelated_score":f"{base/(den*n**.5):.6f}"})
    return trials


def run():
    rows={n:compute(n,manual=n<=16) for n in (4,8,16,32)}
    require(rows[16]["laws"][0]["output_fibre_counts"]=={1:18432,16:896},"published small check")
    proof=split_check32()
    require(proof["fibre"]==rows[32]["punctured_example"]["fibre"],"32 split check")
    return {"exact":rows,"independent_split":proof,"roundtrips":random_roundtrips()}


if __name__=="__main__":
    import json
    out=run()
    print(json.dumps(out["exact"][32],indent=1))
    print(out["roundtrips"])
