"""Exact substring records, GF(2) decoder, cyclic subspace checks. No dependencies.

decode(totals, parity) returns one binary string and XOR masks for the
whole solution space. Input lists run from length 1 through n. Each
returned mask is an integer with the *first* character at bit 0.
"""
from collections import Counter
from itertools import product, accumulate
from random import Random


def reads(word):
    """Return exact first totals and exact sums of binom(weight,2)."""
    B = list(accumulate(map(int,word),initial=0))
    t,h = [],[]
    for k in range(1,len(B)):
        a = b = 0
        for j in range(k,len(B)):
            w=B[j]-B[j-k]
            a+=w
            b+=w*(w-1)//2
        t.append(a)
        h.append(b)
    return tuple(t),tuple(h)


def composition(word):
    """All actual substrings, sorted by length and number of ones."""
    return tuple(tuple(sorted(word[j:j+l].count("1") for j in range(len(word)-l+1)))
                 for l in range(1,len(word)+1))


def fold(h):
    return tuple(h[i]+h[-1-i] for i in range((len(h)+1)//2))


def pack(h):
    return sum((a&1)<<i for i,a in enumerate(h))


def xor_word(s,a):
    return "".join(str(int(t)^((a>>i)&1)) for i,t in enumerate(s))


def prefix_bits(w,length):
    # Division by 1+z in GF(2)[[z]], truncated to length bits.
    shift=1
    while shift<length:
        w^=w<<shift
        shift*=2
    return w&((1<<length)-1)


def columns(n,mask):
    """Use the identity for a single swap. Output bit l-1 is parity at length l."""
    L=n+1
    I=[i+1 for i in range(n//2) if (mask>>i)&1]
    U=[(1<<(L-i))-(1<<i) for i in I]
    R=0
    for w in U:
        R^=w
    for i,w in zip(I,U):
        V=R^w
        t=w&V
        # D[UV] + [U][V], where [U]=(z^i+z^(L-i))/(1+z).
        F=prefix_bits(t^(t<<L)^(V<<i)^(V<<(L-i)),2*L)
        yield F>>L,(1<<(i-1))^(1<<(n-i))


def solve(cols,y=0):
    basis={}
    null=[]
    for v,u in cols:
        while v:
            k=v.bit_length()-1
            if k not in basis:
                basis[k]=(v,u)
                break
            w,t=basis[k]
            v^=w
            u^=t
        else:
            null.append(u)
    a=0
    while y:
        k=y.bit_length()-1
        if k not in basis:
            raise ValueError("inconsistent parity")
        v,u=basis[k]
        y^=v
        a^=u
    return a,null


def decode(totals,parity):
    n=len(totals)
    if n<1 or len(parity)!=n or any(h not in (0,1) for h in parity):
        raise ValueError("expected n first totals and n bits for n >= 1")
    M=(0,)+tuple(totals)
    m=n//2
    b=[2*M[i]-M[i-1]-M[i+1] for i in range(1,m+1)]
    mid=M[1]-sum(b)
    if any(a not in (0,1,2) for a in b) or not 0<=mid<=n%2:
        raise ValueError("invalid pair counts")
    base="".join(str(a//2) for a in b)+(str(mid) if n%2 else "")+"".join(str((a+1)//2) for a in reversed(b))
    totals0,h0=reads(base)
    if tuple(totals)!=totals0:
        raise ValueError("inconsistent totals")
    a,null=solve(columns(n,pack(b)),pack(parity)^pack(h0))
    return xor_word(base,a),null


def orbit_test(n,examples):
    groups=[Counter() for _ in range(5)]
    zeros=0
    for word in map("".join,product("01",repeat=n)):
        if word>word[::-1]:
            continue
        M,h=reads(word)
        Hp=pack(h)
        opts=(composition(word),h,Hp,fold(h),pack(fold(h)))
        for C,key in zip(groups,opts):
            C[M,key]+=1
        x,ker=decode(M,[(b&1) for b in h])
        nullmask=sum((int(a)^int(b))<<i for i,(a,b) in enumerate(zip(x,word)))
        solve(((q,0) for q in ker),nullmask)
        assert len(ker)>0 or word==word[::-1]
        if len(ker)>=2:
            zeros+=1
            if "first_parity" not in examples:
                examples["first_parity"]=[word,next(xor_word(x,q) for q in [0]+ker if xor_word(x,q) not in (word,word[::-1]))]
    counts=[2*sum(x for x in d.values() if x>1) for d in groups]
    assert counts[2]==2*zeros
    assert counts[0]<=counts[1]<=min(counts[2],counts[3]) and max(counts[2],counts[3])<=counts[4]
    # Palindromes are the unique orientation of their pair sums.
    for k in [2,4]:
        assert all(c&(c-1)==0 for c in groups[k].values())
    return dict(n=n,words=1<<n,orbits=((1<<n)+(1<<((n+1)//2)))//2,
                full_records=len(groups[0]),full_bad=counts[0],two_exact_bad=counts[1],
                parity_bad=counts[2],folded_exact_bad=counts[3],folded_parity_bad=counts[4])


def test_identity(bound):
    tests=0
    for n in range(1,bound+1):
        L=n+1
        for a in product((0,1,-1,2,-2),repeat=n//2):
            y=[int(t>0) for t in a]
            w=[int(t<0) for t in a]
            s=y+[0]*(n%2)+w[::-1]
            u=[t//2 if abs(t)==2 else 0 for t in a]
            v=[t if abs(t)==1 else 0 for t in a]
            u=[0]+u+[0]*(n%2)+[-t for t in u[::-1]]
            v=[0]+v+[0]*(n%2)+[-t for t in v[::-1]]
            t=[x-y for x,y in zip(s,u[1:])]
            U=list(accumulate(u))
            V=list(accumulate(v))
            A,h=reads(s)
            B,k=reads(t)
            assert A==B
            delta=[sum(U[i]*(V[i]-V[j-i]) for i in range(max(0,j-L+1),min(L,j+1))) for j in range(2*L-1)]
            assert delta==list(hh-kk for hh,kk in zip(h[::-1],k[::-1]))+[0]+[hh-kk for hh,kk in zip(h,k)]
            conv=[sum(u[i]*v[(j-i)%L] for i in range(L)) for j in range(L)]
            assert (fold(h)==fold(k))==(not any(conv))
            mod2=pack(fold(h))==pack(fold(k))
            assert (not mod2 or not any(x&1 for x in conv))
            if L%2:
                assert mod2==(not any(x&1 for x in conv))
            tests+=1
    return tests


def mask_table(n):
    m=n//2
    bad=fbad=0
    kmax=fmax=0
    for mask in range(1,1<<m):
        cols=list(columns(n,mask))
        _,ker=solve(cols)
        _,fker=solve(((pack(fold(tuple((v>>i)&1 for i in range(n)))),u) for v,u in cols))
        assert 1<=len(ker)<=len(fker)
        kmax=max(kmax,len(ker))
        fmax=max(fmax,len(fker))
        bad+=len(ker)>1
        fbad+=len(fker)>1
    return dict(n=n,masks=1<<m,bad=bad,folded_bad=fbad,max_nullity=kmax,folded_max_nullity=fmax)


def construction(k,d):
    assert k>=3 and d>=5 and k%2==d%2==1
    L=k*d
    r=[int(i%d==1)-int(i%d==d-1)+int(i==d)-int(i==L-d) for i in range(L)]
    z=[int(i%d==1)-int(i%d==d-1) for i in range(L)]
    # Add a cancelling contribution on a second pair of residue classes.
    for i,q in [(2,1),(d+2,-1)]:
        r[i]=q
        r[L-i]=-q
    s="".join(str(int(a>0)) for a in r[1:])
    t="".join(str(int(a-2*b>0)) for a,b in zip(r[1:],z[1:]))
    A,h=reads(s)
    B,h1=reads(t)
    assert s not in (t,t[::-1]) and A==B and fold(h)==fold(h1)
    return dict(k=k,d=d,s=s,t=t,exact_equal=h==h1,parity_equal=pack(h)==pack(h1))


def long_counts(alphabet,n):
    """Independent direct tests of the longest-length cutoff and its lower example."""
    m=n//2
    first=n-m
    # Digits in {0,1,3} are scalar Sidon weights. A base larger than n
    # preserves whole compositions on the same three symbols.
    group=[[Counter(),Counter()] for _ in range(3)]
    classes=[[Counter(),Counter()] for _ in range(3)]
    lower=0
    full=len(alphabet)**n
    for w in product(alphabet,repeat=n):
        if w>w[::-1]:
            continue
        mult=1+(w!=w[::-1])
        def long(word):
            B=list(accumulate(word,initial=0))
            return tuple(tuple(sorted(B[j+l]-B[j] for j in range(n+1-l)))
                         for l in range(first-1,n+1))
        rec=long(w)
        mt=tuple((sum(row),sum(x*x for x in row)) for row in rec)
        for l in range(3):
            group[l][0][rec[l:]]+=mult
            group[l][1][mt[l:]]+=mult
            classes[l][0][rec[l:]]+=1
            classes[l][1][mt[l:]]+=1
        r=[a-b for a,b in zip(w,w[::-1])][:m]
        if any(r[:-1]) and sum(r[:-1])==0 and r[-1]:
            alt=list(w)
            alt[m-1],alt[-m]=alt[-m],alt[m-1]
            assert tuple(alt) not in (w,w[::-1])
            nr=long(alt)
            assert rec[1:]==nr[1:]
            if not r[0]:
                assert rec==nr
            lower+=mult
    # Orbits of size two and singleton palindromes must be distinguished
    # when there are only m lengths. Count words in nonsingleton orbit lists.
    def count_bad(index,l):
        return sum(z for y,z in group[l][index].items() if classes[l][index][y]>1)
    bad=[[count_bad(j,l) for j in (0,1)] for l in range(3)]
    assert bad[0][0]<=bad[1][0]<=bad[2][0] and bad[2][0]>0
    assert lower<=bad[1][0] and all(a<=b for a,b in bad)
    return dict(weights=".".join(map(str,alphabet)),n=n,words=full,m_lengths=bad[2][0],
                m1_lengths=bad[1][0],m1_moments=bad[1][1],m2_lengths=bad[0][0],
                m2_moments=bad[0][1],inner_swap_lower_bound=lower)


def run():
    examples={}
    rows=[orbit_test(n,examples) for n in range(1,16)]
    assert rows[7]["full_bad"]==4
    masks=[mask_table(n) for n in range(2,27)]
    for a,b in zip(rows[1:],masks):
        assert a["parity_bad"]==b["bad"]*(a["words"]//b["masks"])
        assert a["folded_parity_bad"]==b["folded_bad"]*(a["words"]//b["masks"])
    tests=test_identity(11)
    for m in range(1,9):
        for sep in map("".join,product("01",repeat=m)):
            s="01"+"".join(c+"01" for c in sep)
            t="10"+"".join(c+"10" for c in sep)
            assert composition(s)==composition(t)
            assert (s==t[::-1])==(sep==sep[::-1])
    rng=Random(20261214)
    examples["folded"]=[construction(k,d) for k,d in [(3,5),(5,7),(13,11)]]
    for n in (60,64,101,1024,2047):
        s="".join(rng.choices("01",k=n))
        M,h=reads(s)
        t,ker=decode(M,[b&1 for b in h])
        assert t in (s,s[::-1]) and len(ker)==1
    longest=[long_counts((0,1),n) for n in range(5,16)]
    for n in range(5,10):
        longest.extend(long_counts(alphabet,n) for alphabet in [(0,1,3),(0,1,n+1)])
    return dict(records=rows,longest=longest,masks=masks,signed_splits=tests,examples=examples)


if __name__=="__main__":
    import json
    print(json.dumps(run(),indent=2))
