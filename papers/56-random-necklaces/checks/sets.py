"""Exact subset deck checks. Rotations and correlations use integer bitsets."""
from collections import defaultdict, Counter
from itertools import combinations, product
from math import comb


def require(ok, info):
    if not ok:
        raise AssertionError(info)


def rot(z, i, n):
    i %= n
    return (z >> i) | ((z & ((1 << i)-1)) << (n-i))


def inverse(z,n):
    return sum(((z >> j)&1) << ((-j)%n) for j in range(n))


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


def directed_count(x, J, n):
    a = (1 << n)-1
    for j in J:
        a &= rot(x,j,n)
    return a.bit_count()


def thresholds(n):
    reps = necklaces(n)
    answer = {"n": n, "translation_orbits": len(reps)}
    for flip in (False, True):
        candidates = reps if not flip else [x for x in reps if x<=min(rot(inverse(x,n),j,n) for j in range(n))]
        if flip:
            answer["dihedral_orbits"] = len(candidates)
        parts = [candidates] if len(candidates)>1 else []
        for k in range(1,min(n,8)+1):
            # A size-k test can be translated so that it contains zero.
            tests = list(combinations(range(1,n),k-1))
            nxt = []
            for block in parts:
                fine = defaultdict(list)
                for x in block:
                    forward = [rot(x,j,n) for j in range(n)]
                    vals = []
                    for D in tests:
                        u = v = x
                        for j in D:
                            u &= forward[j]
                            if flip:
                                v &= forward[-j]
                        vals.append(u.bit_count()+(v.bit_count() if flip else 0))
                    fine[tuple(vals)].append(x)
                nxt.extend(z for z in fine.values() if len(z)>1)
            parts = nxt
            if not parts:
                break
        require(not parts, ("undistinguished orbits",n,flip))
        answer["common_inversion" if flip else "translations"] = k
    require(answer["translations"] <=4, "order-four failure")
    if n%2==0 and n>10:
        require(answer["translations"]==4, n)
    return answer


def runs(n):
    a,b,c=1,2,n//2-3
    word="1"*a+"0"*b+"1"*c+"0"*a+"1"*b+"0"*c
    x=sum((z=="1")<<i for i,z in enumerate(word))
    y=inverse(x,n)
    require(rot(x,n//2,n)^x == (1<<n)-1, "not complementary")
    require(all(rot(x,i,n)!=y for i in range(n)), "inversion is a translate")
    triples = 0
    for i in range(n):
        for j in range(n):
            J = (0,i,j)
            require(directed_count(x,J,n)==directed_count(y,J,n), ("third deck",n,J))
            triples += 1
    for C in combinations(range(1,n),3):
        J=(0,)+C
        ct,dt=directed_count(x,J,n), directed_count(y,J,n)
        if ct!=dt:
            return {"n":n,"all_ordered_triples_after_translation":triples,"witness":J,"counts":[ct,dt]}
    raise AssertionError("missing fourth order")


def large_example():
    n=2520
    A={0,3,4,5,6,8,9}
    def accept(j, eta):
        a,u,v=j%56,j%9,j%5
        if a%4==0:
            return (eta*(a//4))%14 in A
        if a%4==2:
            return u in {0,1,2}
        return v in ({1,4} if u%3==0 else {2,3})
    J=(0,900,1800,1080,450,730,225,171)
    counts=[]
    for eta in (1,-1):
        B={j for j in range(n) if accept(j,eta)}
        require(len(B)==1029,"wrong cardinality")
        phases=[sum(all((b+s*j)%n in B for j in J) for b in range(n)) for s in (1,-1)]
        counts.append(phases)
    require(counts==[[43,42],[42,44]],counts)
    # Exhaustive local symmetry tests used in the proof, with repeats allowed.
    abc=0
    for i,j in product(range(14), repeat=2):
        p=[sum(all((b+s*d)%14 in A for d in (0,i,j)) for b in range(14)) for s in (1,-1)]
        require(p[0]==p[1], "A local symmetry")
        abc+=1
    domain=list(product(range(9),range(5)))
    def hl(tag,u,v):
        return u in {0,1,2} if tag==0 else v in ({1,4} if u%3==0 else {2,3})
    def block(tag,r,t):
        return sum(1<<i for i,(u,v) in enumerate(domain) if hl(tag,(u+r)%9,(v+t)%5))
    tables={(a,b,c):block(a,b,c) for a in range(2) for b,c in domain}
    mixed=0
    for k in range(1,4):
        for tags in product(range(2),repeat=k):
            for other in product(domain,repeat=k-1):
                masks=[]
                for s in (1,-1):
                    m=tables[tags[0],0,0]
                    for tag,(i,j) in zip(tags[1:],other):
                        m &= tables[tag,(s*i)%9,(s*j)%5]
                    masks.append(m.bit_count())
                require(masks[0]==masks[1], ("mixed",tags,other))
                mixed+=1
    return {"cycle":n,"each_size":1029,"offsets":J,"directed_counts":counts,
            "common_inversion_counts":list(map(sum,counts)),
            "local_A_triples":abc,"local_H_L_tests":mixed,
            "scope":"All pre-order-eight local types, not a brute force list of 2520^7 global offsets."}


def ternary_four():
    """Direct deck test for the two lifted binary signals on F_3^4."""
    points=list(product(range(3),repeat=4))
    def value(t,j):
        a,b,c,selector=t
        d=(-a-b-c)%3
        return (selector==0 and (a+j)%3 < b) or (selector==1 and c < d)
    def prepare(j):
        D=[]
        for d in points:
            D.append(sum(1<<i for i,x in enumerate(points)
                         if value(tuple((u+v)%3 for u,v in zip(x,d)),j)))
        return D
    x,y=prepare(0),prepare(1)
    require(x[0].bit_count()==y[0].bit_count()==18,"ternary sizes")
    count=0
    for i,j in product(range(81),repeat=2):
        require((x[0]&x[i]&x[j]).bit_count()==(y[0]&y[i]&y[j]).bit_count(),"ternary triple")
        count+=1
    for i,j,k in combinations(range(1,81),3):
        a,b=(x[0]&x[i]&x[j]&x[k]).bit_count(),(y[0]&y[i]&y[j]&y[k]).bit_count()
        if a!=b:
            return {"group":"F3^4","each_size":18,"triple_tests":count,
                    "four_offsets":[points[t] for t in (0,i,j,k)],"counts":[a,b]}
    raise AssertionError("missing fourth order")


def ternary_formula():
    seq=[]
    for n in range(1,31):
        opt=1 if n==1 else max([3]+[k for k in range(4,n+2) if 3**(n-k+1) >=(k+1)//2])
        seq.append(opt)
    require(seq[:10]==[1,3,3,4,5,6,6,7,8,9],seq)
    # k=4: no two binary activity vectors that are both nonzero can be opposite on the six-cycle.
    incompatible=0
    for U,W in product(range(1,8),repeat=2):
        test=all(((U>>s)&1)+((W>>t)&1)==1 for s,t in product(range(3),repeat=2) if (s+t)%3 in (0,1))
        require(not test,"ternary activity collision")
        incompatible+=1
    return {"n_1_through_30":seq,"ruled_out_activity_pairs":incompatible}


def run():
    return {"cyclic_exhaustion":[thresholds(n) for n in range(1,19)],
            "even_runs":[runs(n) for n in range(12,62,2)],"common_inversion":large_example(),
            "ternary_first_difference":ternary_four(),"ternary_formula":ternary_formula()}


if __name__=="__main__":
    import json
    print(json.dumps(run(),indent=2))
