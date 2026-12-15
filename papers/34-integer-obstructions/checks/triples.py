"""Finite witnesses for the three sparse-table constructions. Python 3, SymPy."""
from itertools import combinations, permutations, product
from collections import defaultdict, Counter
from pathlib import Path
from random import Random
import csv
import sys
import sympy
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

def sat_assign(n, clauses):
    """Independent enumeration by unit propagation on signed one-in-q clauses."""
    clauses = list(dict.fromkeys(tuple(sorted(c)) for c in clauses))
    assert all(len(set(abs(i) for i in c))==len(c) in (2,3) for c in clauses)
    def go(a):
        while True:
            last=len(a)
            undec = []
            for c in clauses:
                hits=sum(a[abs(i)]==(i>0) for i in c if abs(i) in a)
                free=[i for i in c if abs(i) not in a]
                if hits>1 or hits+len(free)<1:return
                if hits==1 or len(free)==1:
                    for i in free:a[abs(i)] = ((i>0) == (hits==0))
                elif free:undec.append(free)
            if len(a)==last:break
        if not undec:
            assert len(a)==n
            yield tuple(int(a[j+1]) for j in range(n))
            return
        v=abs(min(undec,key=len)[0])
        for val in (0,1):
            b=a.copy();b[v]=val
            yield from go(b)
    return list(go({}))

def obstruction(sols):
    """All row coordinates contribute before elimination of duplicates."""
    # Differences have opposite signed duplicates. Normalization uses only unit row
    # operations: negate rows, then subtract copies and omit resulting zero rows.
    rows = Counter()
    for profile in zip(*sols):
        a = tuple((x-profile[0])*(1-2*profile[0]) for x in profile[1:])
        if any(a):rows[a]+=1
    D = smith_normal_form(Matrix(list(rows)),domain=ZZ)
    diag = [abs(int(D[j,j])) for j in range(min(D.shape))]
    return [x for x in diag if x>1]

def cyclic(m):
    blocks=[tuple(range(k*m,(k+1)*m)) for k in range(3)]
    parts=set()
    def add(a,b,c):
        part=tuple(sorted(tuple(sorted(q)) for q in [a,b,c]))
        assert all(len(X)==m for X in part)
        assert sorted(x for X in part for x in X)==list(range(3*m))
        parts.add(part)
    def replace(X,u,v):return (set(X)-{u})|{v}
    add(*blocks)
    t=[B[0] for B in blocks]
    path=[t.copy()]
    for i in range(1,m):
        for j in range(3):
            t[j]=blocks[j][i]
            path.append(t.copy())
    for old in path:
        for new in permutations(old):
            add(*(replace(B,u,v) for B,u,v in zip(blocks,old,new)))
    for j in range(3):
        U,V,W=blocks[j:]+blocks[:j]
        a,b=set(U),set(V)
        for u,v,w in zip(U,V,W):
            c=replace(b,v,w)
            add(a,c,replace(W,w,v))
            a,b=replace(a,u,v),replace(b,v,u)
            add(a,c,replace(W,w,u))
            add(a,b,W)
    S=sorted({q for p in parts for q in p})
    ix={t:i+1 for i,t in enumerate(S)}
    clauses=[tuple(ix[t] for t in p) for p in sorted(parts)]
    sols=sat_assign(len(S),clauses)
    expected={tuple(int(i in X) for X in S) for i in range(3*m)}
    assert set(sols)==expected and len(sols)==3*m
    assert obstruction(sols)==([m] if m!=1 else [])
    print('cyclic',m,'vars',len(S),'clauses',len(clauses),'states',len(sols),'SNF',obstruction(sols))
    return len(S),clauses,sols

def two_groups(G1,G2):
    n1,g1,_=G1
    n2,g2,_=G2
    n=n1+n2+2
    clauses=[(n-1,n)]
    for gate,offset,gg in [(n-1,0,g1),(n,n1,g2)]:
        for x,y,z in gg:
            n+=1
            clauses.extend([(x+offset,y+offset,-n),(n,z+offset,-gate)])
    sols=sat_assign(n,clauses)
    assert len(sols)==len(G1[2])+len(G2[2])
    print('two blocks',n,len(clauses),len(sols),'SNF',obstruction(sols))
    return n,clauses,sols

def edges(triangle):
    a,b,c=triangle
    return ((a,b),(b,c),(a,c))

def build(n,clauses,sols,name):
    h=Counter(abs(v) for c in clauses for v in c)
    times=Counter()
    # Variable and vertex names are tuples, later converted to contiguous integer labels.
    port={}
    for idx,c in enumerate(clauses):
        for lit in c:
            v=abs(lit)
            port[v,times[v]]=(idx,lit>0)
            times[v]+=1
    colours={}
    def col(p):
        v,x,y=p
        return (x+2*y)%3
    pre=[]
    ren={}
    for v in range(1,n+1):
        s=max(2,h[v])
        def pt(i,j):return (v,i%6,j%(3*s))
        for i,j in product(range(6),range(3*s)):
            u=pt(i,j);a=pt(i+1,j);b=pt(i,j+1);c=pt(i+1,j+1)
            for tri,sign in [((u,a,b),True),((c,a,b),False)]:
                if i==0 and j%3==0 and (v,j//3) in port:
                    idx,positive=port[v,j//3]
                    if sign!=positive:
                        for p in tri:
                            assert p not in ren
                            ren[p]=(-1,idx,col(p))
                        continue
                pre.append((tri,v if sign else -v))
    nid={}
    def number(key,colour):
        if key not in nid:nid[key]=len(nid)
        i=nid[key]
        assert colours.setdefault(i,colour)==colour
        return i
    def midpoint(u,w):
        return number((1,min(u,w),max(u,w)),3-colours[u]-colours[w])
    rows={}
    def put(points,lit):
        x=tuple(sorted(points,key=colours.get))
        assert tuple(colours[p] for p in x)==(0,1,2)
        assert x not in rows
        rows[x]=lit
    for pts,lit in pre:
        a,b,c=(number((0,ren.get(p,p)),col(p)) for p in pts)
        j,k,l=midpoint(a,b),midpoint(b,c),midpoint(c,a)
        put((a,j,l),lit);put((b,k,j),lit);put((c,l,k),lit);put((j,k,l),-lit)
    nv=Counter(abs(t) for t in rows.values())
    for v in range(1,n+1):assert nv[v]==4*(36*max(2,h[v])-h[v])
    tables=[frozenset(x for x,t in rows.items() if a[abs(t)-1]==(t>0)) for a in sols]
    assert len(set(map(len,tables)))==1
    assert set().union(*tables)==set(rows)
    assert not frozenset.intersection(*tables)
    assert len(set(tables))==len(tables)
    M=len(tables[0])
    E0=set(e for x in tables[0] for e in edges(x))
    assert len(E0)==3*M
    peak=0
    for Y in tables:
        assert set(e for x in Y for e in edges(x))==E0
        peak=max(peak,max(Counter(a for x in Y for a in x).values()))
    assert peak<=7
    for i,j in combinations(range(len(sols)),2):
        assert 2*len(tables[i]-tables[j])==sum(nv[v] for v in nv if sols[i][v-1]!=sols[j][v-1])
    assert obstruction([tuple(int(x in Y) for x in rows) for Y in tables])==obstruction(sols)
    print('geometric',name,'M',M,'N',len(rows),'states',len(tables),'peak',peak)
    # The reverse check takes only the first table, discards all construction labels.
    if name=='C2':
        out=Path(__file__).with_name('C2_table.csv')
        with out.open(encoding='ascii',newline='') as f:
            r=csv.reader(f);next(r);Y0=frozenset(tuple(map(int,x)) for x in r)
        assert Y0==tables[0]
    else:Y0=tables[0]
    rebuilt=reverse(Y0)
    assert set(tables)==set(rebuilt)
    if name=='C2':
        union=sorted(frozenset.union(*rebuilt))
        diffs=[tuple(int(x in Y)-int(x in Y0) for x in union) for Y in rebuilt if Y!=Y0]
        assert len(diffs)==5 and Matrix(diffs).rank()==5
        coeff=[sum(z) for z in zip(*diffs)]
        assert not any(y%2 for y in coeff)
        target={x:y//2 for x,y in zip(union,coeff)}
        test=Counter()
        for x,b in target.items():
            for e in edges(x):test[e]+=b
        assert not any(test.values())
        print('  half-sum witness: rank = 5, coordinates',sorted(Counter(target.values()).items()))
        with Path(__file__).with_name('C2_half_sum.csv').open(encoding='ascii',newline='') as f:
            rows=list(csv.reader(f))[1:]
        vals=[tuple(map(int, row)) for row in rows]
        assert [v[:5] for v in vals]==[(*x, int(x in Y0),target[x]) for x in union]
        assert sorted(zip(*(v[5:] for v in vals)))==sorted(diffs)


def reverse(X):
    E=set(e for x in X for e in edges(x))
    A={x[0] for x in X}; B={x[1] for x in X}; C={x[2] for x in X}
    assert not (A&B or B&C or C&A)
    r=defaultdict(set)
    for i,j in E:r[i].add(j)
    candidates=sorted((a,b,c) for a in A for b in r[a]&B for c in r[a]&r[b]&C)
    links=defaultdict(list)
    for i,x in enumerate(candidates):
        for e in edges(x):links[e].append(i)
    assert set(links)==E and set(map(len,links.values()))=={2,3}
    seen={0};todo=[0]
    while todo:
        i=todo.pop()
        for e in edges(candidates[i]):
            for j in links[e]:
                if j not in seen:todo.append(j);seen.add(j)
    assert len(seen)==len(candidates)
    label={};count=0
    for i,x in enumerate(candidates):
        if i in label:continue
        count+=1
        label[i]=count
        todo=[i]
        while todo:
            j=todo.pop()
            for e in edges(candidates[j]):
                if len(links[e])==2:
                    a,b=links[e];k=a+b-j
                    if k not in label:
                        label[k]=-label[j]
                        todo.append(k)
                    else:assert label[k]==-label[j]
    clauses=[tuple(label[i] for i in l) for l in links.values() if len(l)==3]
    aa=sat_assign(count,clauses)
    print('  reconstructed from pairs:',len(candidates),'triangles,',count,'binary components,',
          len(clauses),'three-way positions,',len(aa),'solutions')
    return [frozenset(x for i,x in enumerate(candidates) if a[abs(label[i])-1]==(label[i]>0)) for a in aa]

def weighted(k):
    n=(1<<k)-1;H=1<<(k-1)
    omega=range(1,n+1)
    E={a:tuple(i for i in omega if (a&i).bit_count()%2) for a in omega}
    B={tuple(sorted(T+(i,))):(T,(i,)) for T in E.values() for i in omega if i not in T}
    assert len(B)==n*(H-1)
    clauses0={}
    for p in combinations(omega,2):clauses0[p]=(p[:1],p[1:])
    for T in E.values():
        for t in range(3,H+1):clauses0[T[:t]]=(T[:t-1],T[t-1:t])
    clauses0.update(B)
    S=[(i,) for i in omega]+sorted(clauses0)
    ix={t:i+1 for i,t in enumerate(S)}
    clauses=[(ix[a],ix[b],-ix[u]) for u,(a,b) in clauses0.items()]
    w={s:1 for s in S if 3<=len(s)<=H}
    c=Counter(p for s in w for p in combinations(s,2))
    R=max(c.values())+1
    for p in combinations(omega,2):w[p]=R-c[p]
    A=Counter()
    for s in w:
        for i in s:A[i]+=w[s]
    L=max(A.values())+1
    for b in B:w[b]=L
    for i in omega:w[i,]=2*R+L*(H+1)-A[i]
    assert min(w.values())>=1
    h=Counter(abs(x) for c in clauses for x in c)
    Q=36*max(h.values())+2
    nv={s:4*(36*(Q*w[s]+h[ix[s]])-36*h[ix[s]]) for s in S}
    assert all(nv[s]==144*Q*w[s] for s in S)
    sols=[tuple(int(i in s) for s in S) for i in range(n+1)]
    if k<=4:
        assert set(sols)==set(sat_assign(len(S),clauses))
    for a in sols:
        assert all(a[i-1]+a[j-1]==a[-l-1] for i,j,l in clauses)
    # All pairwise distances, without constructing the repeated literal copies.
    lengths=[nv[s]//2 for s in S]
    ds={sum(t for t,x,y in zip(lengths,a,b) if x!=y) for a,b in combinations(sols,2)}
    assert len(ds)==1
    d=next(u for u in range(k+1) if (1<<(k-u))-1<=u)
    if k<=4:
        # The maximal sets are enlarged halves, so smaller sets may be dropped in this test.
        masks=[sum(1<<(i-1) for i in s) for s in B]
        reached={0}
        for j in range(1,k+1):
            reached={a|b for a in reached for b in masks}
            if (1<<n)-1 in reached:break
        assert j==d
    print('equidistant k',k,'solutions',len(sols),'variables',len(S),'clauses',len(clauses),
          'distance',next(iter(ds)),'target cost',d)

def code():
    # A small fixed sample from the three-partition ensemble.
    rng=Random(150)
    n=18
    partitions=[]
    for t in range(3):
        q=list(range(n))
        rng.shuffle(q)
        partitions.extend(q[j:j+6] for j in range(0,n,6))
    masks=[sum(1<<i for i in P) for P in partitions]
    words=[x for x in range(1<<n) if all((x&m).bit_count()%2==0 for m in masks)]
    assert len(words)>=1<<(n//2)
    # Explicit local encoding, all variables and incidence constraints.
    vals=[tuple((x>>i)&1 for x in words) for i in range(n)]
    constraints=[]
    def variable(a):
        assert set(a)=={0,1}
        vals.append(tuple(a));return len(vals)
    def summation(indices,target=None):
        last=indices[-1]
        if len(indices)==1:
            assert target is not None
            constraints.append((last,-target));return
        cur=indices[0]
        for i in indices[1:-1]:
            w=variable(tuple(a+b for a,b in zip(vals[cur-1],vals[i-1])))
            constraints.append((cur,i,-w));cur=w
        constraints.append((cur,last,-target) if target else (cur,last))
    for mask,pos in zip(masks,partitions):
        choices=sorted({w&mask for w in words})
        y={p:variable([int(w&mask==p) for w in words]) for p in choices}
        summation(list(y.values()))
        for i in pos:summation([v for p,v in y.items() if (p>>i)&1],i+1)
        assert all(c>=len(words)//64 for c in Counter(w&mask for w in words).values())
    assert all(sum(row[abs(i)-1]==(i>0) for i in C)==1 for row in zip(*vals) for C in constraints)
    print('coding illustration n',n,'codewords',len(words),'minimum distance',
          min(w.bit_count() for w in words if w),'variables',len(vals),'clauses',len(constraints))

if __name__=='__main__':
    print('Python',sys.version.split()[0],'SymPy',sympy.__version__)
    cases={m:cyclic(m) for m in [1,2,3,4,5,7,11,13]}
    productcase=two_groups(cases[2],cases[4])
    assert obstruction(productcase[2])==[2,4]
    xx=two_groups(cases[2],cases[3])
    assert obstruction(xx[2])==[6]
    for m in [1,2,3]:
        build(*cases[m],name='C'+str(m))
    # A signed instance with both binary and ternary clauses.
    neg=[(1,-2,3),(-1,4),(2,-5)]
    build(5,neg,sat_assign(5,neg),'signed')
    code()
    for k in [3,4,5,6]:weighted(k)
    print('All checks passed.')
