"""ACR-H00. Run with python -B verification/check.py. Standard library only."""
from collections import Counter, defaultdict
from itertools import combinations, product, permutations
from math import comb
from pathlib import Path
import json

def bound(k):
    return 6**(k//2) * 2**(k%2)

def shape(k):
    return (k+1)//2, int(k%2 == 0)

def pack(bits):
    return sum(int(b) << i for i,b in enumerate(bits))

def rows(k, world):
    s,e = shape(k)
    for pre in product(range(3), repeat=s+e-1):
        a = pre + ((world-sum(pre))%3,)
        for signs in product(range(2), repeat=s):
            row = []
            for h,flip in enumerate(signs):
                for j in range(3):
                    bit = flip ^ int(j == a[h])
                    row.extend((bit,1-bit))
            if e:
                row.extend(int(j == a[-1]) for j in range(3))
            yield pack(row)

def moves(k):
    s,e = shape(k)
    # Each permutation sends the old coordinate index to the new one.
    for pre in product(range(3), repeat=s+e-1):
        shifts = pre + ((-sum(pre))%3,)
        for flips in product(range(2), repeat=s):
            dest = [6*h + 2*((j+shifts[h])%3) + (u^flips[h])
                    for h in range(s) for j in range(3) for u in range(2)]
            if e:
                dest.extend(6*s + (j+shifts[-1])%3 for j in range(3))
            yield tuple(dest)

def move(x,g):
    return sum(((x>>j)&1) << t for j,t in enumerate(g))

def columns(n,world):
    return [pack((x>>j)&1 for x in world) for j in range(n)]

def one_counts(n,world,k):
    c=columns(n,world)
    def visit(start,left,mask):
        for j in range(start,n):
            inside = mask & c[j]
            yield inside.bit_count()
            if left > 1:
                yield from visit(j+1,left-1,inside)
    return tuple(visit(0,min(n,k),(1<<len(world))-1))

def all_tests(n,fam):
    # Direct recursion. For each position choose wildcard, 0 or 1.
    cols = list(zip(*(columns(n,W) for W in fam)))
    hist=Counter()
    def visit(i,a,b,c):
        if i == n:
            hist[(a.bit_count(),b.bit_count(),c.bit_count())]+=1
            return
        p,q,r=cols[i]
        visit(i+1,a,b,c)
        visit(i+1,a&~p,b&~q,c&~r)
        visit(i+1,a&p,b&q,c&r)
    visit(0,*[(1<<len(W))-1 for W in fam])
    return hist

def block_hist(k):
    # Compute the full distribution of integer responses, grouping equal
    # response triples in a single block before convolving on C_3.
    s,e=shape(k)
    totals=Counter({(1,0,0):1})
    for kind in ('pair',)*s+('mark',)*e:
        if kind == 'pair':
            h=all_tests(6,[list(rows(1,t)) for t in range(3)])
        else:
            h=all_tests(3,[[1<<t] for t in range(3)])
        next_totals=Counter()
        for a,i in totals.items():
            for b,j in h.items():
                v=tuple(sum(a[r]*b[(t-r)%3] for r in range(3)) for t in range(3))
                next_totals[v]+=i*j
        totals=next_totals
    return totals

def two_questions(k,fam):
    s,e=shape(k)
    # Two top entries equal to 0 force the unqueried index to be the digit.
    # In the even case choose digit t by the single marked position.
    out=[]
    for t in (0,1):
        zeros = [6*h+2*j for h in range(s) for j in range(3)
                 if j != (t if h==0 and not e else 0)]
        ones = [6*s+t] if e else []
        assert len(zeros)+len(ones) == k+1
        mask=sum(1<<j for j in zeros+ones)
        target=sum(1<<j for j in ones)
        out.append([sum((x&mask)==target for x in W) for W in fam])
    assert out == [[1,0,0],[0,1,0]]
    return out

def check_one(k):
    n=3*(k+1)
    fam=[sorted(rows(k,j)) for j in range(3)]
    m=bound(k)
    assert all(len(W)==m and len(set(W))==m for W in fam)
    assert len(set().union(*fam))==3*m
    group=list(moves(k))
    assert len(group)==len(set(group))==m
    assert all(sorted(g)==list(range(n)) for g in group)
    for W in fam:
        assert sorted(move(W[0],g) for g in group) == W
    target=one_counts(n,fam[0],k)
    assert all(one_counts(n,W,k)==target for W in fam[1:])
    assert len(target)==sum(comb(n,j) for j in range(1,k+1))
    # Inclusion-exclusion recovers each mixed assignment on the same positions.
    hist=block_hist(k)
    assert sum(hist.values())==3**n
    assert max(len(set(q)) for q in hist)==2
    if k<=3:
        assert all_tests(n,fam)==hist
    result=dict(k=k, positions=n, orbit_size=m, all_one_tests=len(target),
                patterns_including_empty=3**n, max_distinct_on_three=2,
                nonconstant_patterns=sum(v for key,v in hist.items() if len(set(key))>1),
                two_counts=two_questions(k,fam))
    if k<=4:
        seen=set()
        for x in range(1<<n):
            if x not in seen:
                W={move(x,g) for g in group}
                seen.update(W)
                # Count each group element, including the stabilizer.
                values=one_counts(n,W,k)
                if all(v*(m//len(W))==z for v,z in zip(values,target,strict=True)):
                    result['full_fibre_size']=result.get('full_fibre_size',0)+1
        assert result['full_fibre_size']==(4 if k==1 else 3)
    return result

def group_action(name):
    if name=='A4' or name=='S3':
        h=4 if name=='A4' else 3
        def even(p):
            return sum(a>b for a,b in combinations(p,2))%2==0
        group=[p for p in permutations(range(h)) if name=='S3' or even(p)]
        def mul(a,b):
            return tuple(a[i] for i in b)
    else:
        r=4 if name=='Q8' else int(name[1:])
        group=list(product(range(r),range(2)))
        def mul(a,b):
            i,j=a
            t,u=b
            return ((i+(-1)**j*t+2*j*u*(name=='Q8'))%r,(j+u)%2)
    assert any(mul(a,b)!=mul(b,a) for a,b in product(group,repeat=2))
    ps=[tuple(group.index(mul(a,b)) for b in group) for a in group]
    assert all(tuple(p[i] for i in q) in ps for p,q in product(ps,repeat=2))
    return ps

def small_actions(name):
    gs=group_action(name)
    n=len(gs)
    seen=set()
    store=defaultdict(list)
    # All fourfold monomials through multiplicity, one representative per
    # orbit of index sets. Check all binary configurations up to the action.
    masks=[sum(1<<j for j in S) for h in range(1,5) for S in combinations(range(n),h)]
    reps=[t for t in masks if min(move(t,g) for g in gs)==t]
    limits=[sum(t.bit_count()<=k for t in reps) for k in range(1,5)]
    for x in range(1<<n):
        if x in seen:
            continue
        W={move(x,g) for g in gs}
        seen.update(W)
        sig=tuple(sum(y&t==t for y in W)*(n//len(W)) for t in reps)
        for k,cut in enumerate(limits,1):
            store[k,sig[:cut]].append(len(W))
    assert len(seen)==1<<n
    out={}
    for k in range(1,5):
        classes=[vals for (depth,key),vals in store.items() if depth==k]
        triples=[sorted(v)[2] for v in classes if len(v)>=3]
        assert all(m>=bound(k) for m in triples)
        out[k]=dict(max_fibre=max(map(len,classes)),
                    min_cap_for_three=min(triples,default=None))
    return dict(group=name,action="left regular",order=n,
                orbits=sum(len(V) for V in classes),orders=out)

def six_ring():
    gs=[tuple((r+e*j)%6 for j in range(6)) for r in range(6) for e in (1,-1)]
    reps={min(move(x,g) for g in gs) for x in range(64) if x.bit_count()==3}
    out=sorted(sum(move(x,g)&3==3 for g in gs) for x in reps)
    assert out==[0,2,4]
    return out

if __name__=='__main__':
    result={'construction':[check_one(k) for k in range(1,9)],
            'nonabelian':[small_actions(g) for g in ('S3','D4','Q8','D5','D6','A4','D7','D8')],
            'three_orbits_one_count_dihedral_six':six_ring()}
    target=Path(__file__).with_name('results.json')
    assert json.loads(json.dumps(result))==json.loads(target.read_text(encoding='utf8'))
    print('OK. Constructions through k=8, direct pattern enumeration through k=3,')
    print('full example fibres through k=4, eight small regular actions, six-ring check.')
