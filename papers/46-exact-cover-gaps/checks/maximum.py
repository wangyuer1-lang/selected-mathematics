"""Exact-cover and integer checks for the projection theorem. Standard library."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import gcd
import platform

def faces(x):
    return tuple((j,x[:j]+x[j+1:]) for j in range(len(x)))

def indices(z):
    while z:
        b = z & -z
        yield b.bit_length()-1
        z ^= b

def rank(rows):
    """Rational rank via fraction-free elimination."""
    base = {}
    for row in rows:
        a = list(row)
        while any(a):
            j = next(i for i,x in enumerate(a) if x)
            if j not in base:
                base[j] = a
                break
            b = base[j]
            a = [b[j]*x-a[j]*y for x,y in zip(a,b)]
            g = gcd(*a)
            if g>1:a = [x//g for x in a]
    return len(base)

def check_instance(F, costs=True, show_cube=False):
    # F contains actual frozensets of rows.
    assert len(F)>1
    common = frozenset.intersection(*F)
    F = [set(Y-common) for Y in F]
    V = sorted(set.union(*F))
    pos = defaultdict(set)
    for i,x in enumerate(V):
        for e in faces(x):
            pos[e].add(i)
    seen = {0}
    stack = [0]
    while stack:
        i = stack.pop()
        for e in faces(V[i]):
            stack.extend(pos[e]-seen)
            seen.update(pos[e])
    if len(seen)<len(V):return
    m = len(F[0])
    t = len(V)-2*m
    q = max(map(len,pos.values()))
    assert min(map(len,pos.values()))>=2
    assert sum(len(C)-2 for C in pos.values()) == len(V[0])*t
    if t==0:
        assert len(F)==2
        return
    def vec(S):return tuple(int(i in S) for i in range(len(V)))
    d = len(V) - rank(vec(C) for C in pos.values())
    # A rank certificate for the larger cases comes from one-step neighbours.
    selected = F if costs else [F[0]] + F[1:5]+F[-4:]
    h = rank((int(x in Y)-int(x in F[0]) for x in V) for Y in selected[1:])
    assert h<=d<=t+1
    if costs:
        assert len(F)<=1+(1<<(h-1))<=1+(1<<t)
        def cost(Y):
            missed = [Y-Z for Z in F if Z!=Y]
            for i in range(1,len(Y)+1):
                if any(all(C & set(P) for C in missed) for P in combinations(Y,i)):
                    return i
        tau = list(map(cost,F))
        assert max(tau)<=h-1
    else:
        tau = [None]
    if len(F)==(1<<t)+1:
        assert q==3 and m>=t*(1<<(len(V[0])-1))
        occur = Counter(x for Y in F for x in Y)
        byprivate = [i for i,Y in enumerate(F) if any(occur[x]==1 for x in Y)]
        assert byprivate and (t==1 or len(byprivate)==1)
        outsider = byprivate[0]
        if costs:
            assert sorted(tau)==[1]+[t]*(1<<t)
        if show_cube:
            others = [Y for i,Y in enumerate(F) if i!=outsider]
            # Split literal profiles up to complementation on the remaining solutions.
            # Byte strings avoid incremental construction of large integers.
            eq = defaultdict(set)
            co = bytes.maketrans(b'\x00\x01', b'\x01\x00')
            for x in V:
                profile = bytes(int(x in Y) for Y in others)
                eq[profile].add(x)
            fields = [b for b in eq if b[0] and 0 in b]
            assert len(fields)==t
            assert len(set(zip(*fields)))==1<<t
            assert len(eq)<=2*t+2
            for p in fields:
                left,right = eq[p],eq[p.translate(co)]
                assert left and right
                face = lambda S: Counter(e for x in S for e in faces(x))
                assert face(left)==face(right)
                B = {e for e in face(left) if len(pos[e])==3}
                assert len(B)==len(V[0])
                labels = [set() for _ in V[0]]
                for j,values in B:
                    for k,v in zip((k for k in range(len(V[0])) if k!=j),values):
                        labels[k].add(v)
                assert all(len(s)==1 for s in labels)
                assert B==set(faces(tuple(next(iter(s)) for s in labels)))
            # Check full affine rank by t neighbours and one outsider, even for large F.
            origin = others[0]
            vertices = dict(zip(zip(*fields),others))
            independent = [F[outsider]] + [vertices[tuple(int(i!=j) for j in range(t))]
                                           for i in range(t)]
            h = rank((int(x in Y)-int(x in origin) for x in V) for Y in independent)
            assert h==d==t+1
    return (t,q,len(F),h,d,min(tau),max(tau))

def all_small(a,b,c):
    triples = list(product(range(a),range(b),range(c)))
    loc = {f:i for i,f in enumerate(sorted(set(e for x in triples for e in faces(x))))}
    bit = [sum(1<<loc[f] for f in faces(x)) for x in triples]
    groups = defaultdict(list)
    def extend(start,used,rows):
        groups[used].append(rows)
        for j in range(start,len(triples)):
            if not used & bit[j]:
                extend((j//c+1)*c,used|bit[j],rows|(1<<j))
    extend(0,0,0)
    out = Counter()
    unique = 0
    for L in groups.values():
        if len(L)==1:unique+=1;continue
        F = [frozenset(triples[x] for x in indices(z)) for z in L]
        data = check_instance(F,show_cube=True)
        if data:out[data]+=1
    print('box',a,b,c,'tables',sum(map(len,groups.values())),'fibres',len(groups),
          'unique',unique,'connected positive t',sum(out.values()))
    print('(t,max degree,#solutions,h,d,min tau,max tau) -> number of labelled fibres')
    for rec,n in sorted(out.items()):
        print(rec,n)
    if a==b==c==3:
        assert (sum(map(len,groups.values())),len(groups),unique)==(11776,10712,9820)
        assert sum(out.values())==136

def base_example(r,s,t):
    base = [(a,)+v for a in (0,1) for v in product(range(s),repeat=r-1)
            if sum(v)%s==a]
    assert t<=len(base)
    X = set(base)
    for i,x in enumerate(base[:t]):
        for mask in range(1,1<<r):
            if mask.bit_count()%2==0:
                X.add(tuple(s+i if (mask>>j)&1 else old for j,old in enumerate(x)))
    return frozenset(X)

def complete(X):
    E = set(e for x in X for e in faces(x))
    assert len(E)==len(X)*len(next(iter(X)))
    index = {e:j for j,e in enumerate(sorted(E))}
    labels = sorted({x[0] for x in X})
    candidates = sorted({(a,)+y for a in labels for j,y in E if j==0
                         and all(e in E for e in faces((a,)+y))})
    mask = [sum(1<<index[e] for e in faces(x)) for x in candidates]
    on = [0]*len(E)
    for k,z in enumerate(mask):
        for i in indices(z):on[i]|=1<<k
    blocked=[]
    for z in mask:
        conflict=0
        for i in indices(z):conflict|=on[i]
        blocked.append(conflict)
    def visit(left,free,chosen):
        if not left:
            yield frozenset(candidates[k] for k in indices(chosen))
            return
        avail = None
        for i in indices(left):
            b = on[i]&free
            if avail is None or b.bit_count()<avail.bit_count():
                avail = b
                if avail.bit_count()<2:break
        for k in indices(avail):
            yield from visit(left^mask[k],free & ~blocked[k],chosen|(1<<k))
    F = list(visit((1<<len(E))-1,(1<<len(candidates))-1,0))
    assert X in F and len(set(F))==len(F)
    return F

def sharp():
    print('r s t M solutions h d')
    for r,s,t in ([(3,max(2,t),t) for t in range(1,14)] +
                  [(3,2,4),(3,4,8),(4,2,3),(4,2,8),(4,3,7),(5,2,4),(6,2,3)]):
        X = base_example(r,s,t)
        F = complete(X)
        assert len(F)==(1<<t)+1
        data=check_instance(F,costs=(t<=4 and len(X)<30),show_cube=True)
        assert data[:5]==(t,3,len(F),t+1,t+1)
        assert len(X)==2*s**(r-2)+(2**(r-1)-1)*t
        print(r,s,t,len(X),len(F),data[3],data[4])

if __name__=='__main__':
    print('Python',platform.python_version())
    all_small(3,3,3)
    all_small(3,3,4)
    sharp()
    # Test a fibre outside the degree-three hypothesis, without assuming its size.
    X=frozenset((i,j,(i+j)%4) for i in range(4) for j in range(4))
    F=complete(X)
    t,q,l,_,d,_,_=check_instance(F,False)
    V=sorted(set().union(*F))
    h=rank((int(x in Y)-int(x in X) for x in V) for Y in F)
    assert (t,q,l,h,d)==(32,4,576,27,27)
    print('Latin squares of order 4: (t, max degree, solutions, h, d)',t,q,l,h,d)
    print('All checks passed.')
