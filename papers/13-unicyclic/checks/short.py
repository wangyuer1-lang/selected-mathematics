"""Short-cycle argument. Exact arithmetic throughout, no graph library required."""
from itertools import permutations, product
from collections import defaultdict, Counter

def canonical(w):
    return min(t[i:]+t[:i] for t in (w,w[::-1]) for i in range(len(w)))


def profile(w):
    e=tuple(tuple(sorted((x,y))) for x,y in zip(w,w[1:]+w[:1]))
    if len(set(e))==1:
        return ((e[0],len(e)),)
    runs=[]
    for i,a in enumerate(e):
        if e[i-1]==a:
            continue
        d=1
        while e[(i+d)%len(w)]==a:
            d+=1
        runs.append((a,d))
    return tuple(sorted(runs))


def normalize_pair(a,b):
    # Compare words after one common relabelling and two independent dihedral moves.
    return min(tuple(sorted(canonical(tuple(p[j] for j in w)) for w in (a,b)))
               for p in permutations(range(max(a)+1)))


def moment(w, offsets):
    return Counter(tuple(sorted(w[(i+d*j)%len(w)] for j in offsets))
                   for i in range(len(w)) for d in (-1,1))


def expand(*factors):
    poly=Counter({():1})
    for factor in factors:
        t=Counter()
        for a,x in poly.items():
            for b,y in factor.items():
                t[tuple(sorted(a+b))]+=x*y
        poly=t
    return poly


def compare(x,y):
    return all(x[k]==y[k] for k in set(x)|set(y))


def difference(a,b,slots):
    r=moment(a,slots)
    r.subtract(moment(b,slots))
    return r


def check(n):
    groups=defaultdict(list)
    for k in range(1,n+1):
        for w in product(range(k),repeat=n):
            if len(set(w))!=k or w!=canonical(w):
                continue
            groups[profile(w)].append(w)
    pairs=sorted({normalize_pair(a,b) for G in groups.values() for a in G for b in G if a<b})
    rows=(sum(map(len,groups.values())),len(groups),len(pairs))
    assert rows=={3:(4,4,0),4:(14,14,0),5:(61,61,0),6:(414,381,3)}[n]
    print(n, "words, profiles, unresolved pairs up to relabelling",rows)
    if n<6:
        return
    compact=[("".join(map(str,a)), "".join(map(str,b))) for a,b in pairs]
    assert compact==[("001023","001032"),("010213","012031"),("012034","012043")]
    def diff(i,j): return {(i,):1,(j,):-1}
    for j,targets in enumerate([
         ({():-2},diff(0,1),diff(2,3)),
         ({():2},diff(0,1),{(0,):1,(1,):1,(2,):-1,(3,):-1}),
         ({():-2},diff(1,2),diff(3,4))]):
        assert compare(difference(*pairs[j],(0,2)),expand(*targets))
    assert compare(difference(*pairs[1],(0,1,2)),expand({():2},diff(0,1),{(0,1):1,(2,3):-1}))
    print("All four factorizations verified as polynomial identities.")


if __name__=="__main__":
    for size in range(3,7):
        check(size)
