"""Finite proof for ACR-C00B. Standard library only, Python >=3.10, assertions on.

Use --emit once to create the CSV files in an empty output directory.
The default mode computes everything from scratch and checks those files.
The previous manuscript's nine.csv projection is the only input data.
"""
from pathlib import Path
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd
import csv
import io
import sys
import platform
from fractions import Fraction

HERE = Path(__file__).resolve().parent
FILES = {}
assert __debug__

def put_csv(name, rows):
    f=io.StringIO()
    w=csv.writer(f,lineterminator='\n')
    w.writerows(rows)
    FILES[name]=f.getvalue()

def outputs():
    for name, content in FILES.items():
        path=HERE/name
        if '--emit' in sys.argv and not path.exists():
            with path.open('x',encoding='utf-8-sig',newline='') as h:h.write(content)
        assert path.read_text(encoding='utf-8-sig')==content, name
        print('Checked',name,'rows excluding header',content.count('\n')-1)

# A graph is a tuple of integer adjacency bit masks, indexed from zero.
def delete(rows,i):
    t=(1<<i)-1
    return tuple((r&t)|((r>>1)&~t) for j,r in enumerate(rows) if j!=i)

def relabel(g,seq):
    return tuple(sum((g[i]>>j&1)<<k for k,j in enumerate(seq))for i in seq)
@lru_cache(None)
def canon(g):
    # Exact canonical adjacency. Every branch ends with a relabelling.
    if len(g)<2:return g
    def rec(L):
        while True:
            masks=[sum(1<<v for v in b)for b in L]
            new=[]
            for b in L:
                D=defaultdict(list)
                for v in b:D[tuple((g[v]&t).bit_count()for t in masks)].append(v)
                new.extend(D[t]for t in sorted(D))
            if len(new)==len(L):break
            L=new
        for i,b in enumerate(L):
            if len(b)==1:continue
            reps=[]
            for v in b:
                if all((g[v]^g[w])&~((1<<v)|(1<<w))for w in reps):reps.append(v)
            if len(reps)==1:continue
            return min(rec(L[:i]+[[v],[w for w in b if w!=v]]+L[i+1:]) for v in reps)
        return relabel(g,sum(L,[]))
    return rec([list(range(len(g)))])
def encode(g):
    return sum(((g[j]>>i)&1)<<(j*(j-1)//2+i)for j in range(len(g)) for i in range(j))
def edges(g):
    return tuple((i,j) for i in range(len(g)) for j in range(i+1,len(g)) if g[i]>>j&1)
def from_edges(n,ee):
    a=[0]*n
    for i,j in ee:
        a[i]|=1<<j
        a[j]|=1<<i
    return tuple(a)

def edgelist(g):
    return ' '.join('%d-%d'%(i,j) for i,j in edges(g))

def connected_left(g,remove):
    a=((1<<len(g))-1)^remove
    if not a:return True
    wave=a&-a
    reached=wave
    while wave:
        x=wave&-wave
        wave^=x
        b=g[x.bit_length()-1]&a&~reached
        wave|=b
        reached|=b
    return reached==a

@lru_cache(None)
def catalogue(n):
    if n==0:return [()]
    H=set()
    for q in catalogue(n-1):
        for a in range(1<<(n-1)):
            base=tuple(t+(((a>>i)&1)<<(n-1)) for i,t in enumerate(q))+(a,)
            H.add(canon(base))
    assert len(H)==[1,1,2,4,11,34,156,1044][n]
    return sorted(H,key=lambda q:(len(edges(q)),encode(q)))

# Fraction-free row operations. Indices can themselves be graph keys.
def clean(v):
    return {i:c for i,c in v.items() if c}
def primitive(v):
    if not v:return v
    h=gcd(*v.values())
    if v[min(v)]<0:h=-h
    if h==1:return v
    return {a:b//h for a,b in v.items()}
def sub(v,w,i):
    a=w[i];b=v[i];d=gcd(a,b)
    a//=d;b//=d
    z={j:c*a for j,c in v.items()}
    for j,c in w.items():z[j]=z.get(j,0)-b*c
    return primitive(clean(z))
def insert(R,v):
    v=primitive(clean(v))
    while v:
        i=min(v)
        if i not in R:R[i]=v;return True
        v=sub(v,R[i],i)
    return False
def span(cols):
    R={}
    for v in cols:insert(R,v)
    return R
def reduce_back(R):
    for i in sorted(R,reverse=True):
        v=R[i]
        for j in sorted(v):
            if j!=i and j in R and j in v:v=sub(v,R[j],j)
        R[i]=v
    return R

@lru_cache(None)
def words(g):
    if not g:return {0:1}
    C=Counter()
    for i,r in enumerate(g):
        for key,c in words(canon(delete(g,i))).items():
            C[8*key+r.bit_count()]+=c
    return dict(C)
def word_rows(G):
    R=defaultdict(dict)
    for g in G:
        for w,v in words(g).items():R[w][g]=v
    return R.values()
def exposure(g,order):
    mask=w=0
    for u in order:
        w=8*w+(g[u]&mask).bit_count()
        mask|=1<<u
    return w

S4=list(permutations(range(4)))
sgn={p:(-1)**sum(a>b for j,a in enumerate(p) for b in p[j+1:]) for p in S4}
A4=[p for p in S4 if sgn[p]==1]
T=tuple(range(4))
odd=(1,0,2,3)
P4=((0,1),(1,2),(2,3))
P5=((0,1),(1,2),(2,4),(3,4))
C6=((0,1),(0,2),(1,4),(2,5),(3,4),(3,5))

def signed_core(g):
    L=Counter()
    for p in S4:L[relabel(g,p+tuple(range(4,len(g))))]+=sgn[p]
    return clean(L)
def passes(g):
    L=signed_core(g)
    if not L:return False
    for u in permutations(range(len(g))):
        if tuple(i for i in u if i<4)!=T:continue
        C=Counter()
        for h,w in L.items():C[exposure(h,u)]+=w
        if any(C.values()):return False
    return True
def flags(marks):
    ret=set()
    n=4+marks
    for g in catalogue(n):
        for u in combinations(range(n),4):
            r=tuple(i for i in range(n) if i not in u)
            q=relabel(g,u+r)
            if passes(q):
                ret.add(min(relabel(q,p+s) for p in S4 for s in permutations(range(4,n))))
    return sorted(ret,key=lambda g:(len(edges(g)),g))

def add_parts(g,c,ee):
    n=len(g)
    return from_edges(n+len(c),edges(g)+tuple((n+i,n+j) for i,j in ee)
                        +tuple((n+i,j) for i,k in enumerate(c) for j in range(n) if k>>j&1))

def swap_pair(F,c,e):
    return add_parts(F,c,e),add_parts(relabel(F,odd+tuple(range(4,len(F)))),c,e)
def permute_mask(c,p):
    return (c&~15)|sum(1<<p[i]for i in range(4)if c>>i&1)
def copy_orbit(C,E):
    Y=[];B=[]
    for p in A4:
        base=len(Y)
        Y.extend(permute_mask(x,p) for x in C)
        B.extend((base+i,base+j)for i,j in E)
    return tuple(Y),tuple(B)

def marked_soil(z):
    C,E=copy_orbit((19,5),((0,1),))
    if z is not None:C+=tuple(sorted({permute_mask(z,p)for p in A4}))
    return C,E

@lru_cache(None)
def outer(t,C,E,n):
    # Unordered selections with the indicated terminal and fixed positions.
    g=add_parts((0,)*n,C,E)
    cnt=Counter()
    for Z in combinations(range(n,len(g)),7-len(t)):
        cnt[relabel(g,t+Z)]+=1
    return cnt
def marked_column(f,z):
    # At most one fixed position here. Signed total is divided by 12.
    C,E=marked_soil(z)
    out=Counter()
    for t in (T,(0,1,2,4),(0,1,2,3,4)):
        mass=Counter()
        for g,v in signed_core(f).items():mass[relabel(g,t)]+=v
        mass=clean(mass)
        if not mass:continue
        factor=4 if t==(0,1,2,4) else 1
        for u,n in outer(t,C,E,5).items():
            for h,w in mass.items():
                x=tuple(a|b for a,b in zip(u,h+(0,)*(7-len(h))))
                out[canon(x)]+=factor*w*n
    assert all(x%12==0 for x in out.values())
    return clean({g:x//12 for g,x in out.items()})

def two_mark_column(g,x,y):
    # Difference with both marks present, only the alternating edge part.
    z=Counter()
    for t,s in signed_core(g).items():
        h=add_parts(t,[3+16*x,5+16*y],[])
        for j in range(4):
            q=delete(h,j)
            z[canon(q)]-=s
            z[canon(q[:5]+(q[5]|64,q[6]|32))]+=s
    return clean(z)

def bare_parts(b,tri):
    c=tuple(sum(1<<i for i,t in enumerate(b)if t>>u&1) for u in range(3))
    J=((0,1),(1,2),(0,2))[:2+tri]
    return c,J
def bare_column(b,tri):
    # The induced-vector mixed edge differences on a connected exterior.
    c,J=bare_parts(b,tri)
    v=Counter()
    for d in range(2,len(J)+1):
        for K in combinations(J,d):
            for s in range(d+1):
                for M in combinations(K,s):
                    for f,u in signed_core(from_edges(4,P4)).items():
                        v[canon(add_parts(f,c,M))]+=(-1)**(d-s)*u
    return clean(v)
def certify_bare(G,H):
    C=Counter()
    for U in combinations(range(4,len(G)),3):
        C[canon(relabel(G,T+U))]+=1
        C[canon(relabel(H,T+U))]-=1
    return clean(C)

def switch_space():
    f4,f5,f6=[flags(i) for i in range(3)]
    print('Core classes',list(map(len,(f4,f5,f6))))
    assert list(map(len,(f4,f5,f6)))==[1,5,22]
    # All ordered-word linear tests on four labelled vertices.
    path=signed_core(from_edges(4,P4))
    assert passes(from_edges(4,P4))
    assert passes(from_edges(5,P5))
    assert passes(from_edges(6,C6))
    for m in range(7):
        graphs=[from_edges(4,u)for u in combinations(list(combinations(range(4),2)),m)]
        rows=[]
        for p in S4:
            q=defaultdict(dict)
            for g in graphs:q[exposure(g,p)][g]=1
            rows+=list(q.values())
        assert len(graphs)-len(span(rows))==(m==3)
    print('Four labelled vertices. Nullities by edge count 0 0 0 1 0 0 0')
    for g in f5:
        rr=Counter()
        for q,w in signed_core(g).items():rr[relabel(q,(0,1,2,4))]+=w
        assert not clean(rr) or primitive(clean(rr))==primitive(path)

    basis={};chosen=[];manifest=[];vects={}
    def keep(label,v,A,B):
        assert all(x in catalogue(7)for x in v)
        if insert(basis,v):
            chosen.append(label)
            vects[label]=v
            for k,Q in enumerate((A,B)):
                manifest.append((label,'GH'[k],len(Q),len(edges(Q)),edgelist(Q)))
            return True
        return False
    for tri in (0,1):
        for b in combinations(range(8),4):
            v=bare_column(b,tri)
            if not v:continue
            label=('T' if tri else 'P')+''.join(map(str,b))
            A,B=swap_pair(from_edges(4,P4),*copy_orbit(*bare_parts(b,tri)))
            if keep(label,v,A,B):assert certify_bare(A,B)==v
    assert len(basis)==38
    print('Unmarked rank',len(basis),'verified direct exterior triples on each selected pair')
    for z in (None,1,3):
        v=marked_column(from_edges(5,P5),z)
        a='M'+('0' if z is None else str(z))
        assert keep(a,v,*swap_pair(from_edges(5,P5),*marked_soil(z)))
    assert len(basis)==41
    palette=[None]+[tag+(1<<j)-1 for tag in (0,16) for j in range(5)]
    for f in f5:
        for z in palette:assert not insert(basis,marked_column(f,z))
    print('One mark. All',len(f5)*len(palette),'columns checked, rank',len(basis))
    for g in f6:
        for x,y in combinations(range(4),2):
            assert not insert(basis,two_mark_column(g,x,y))
    print('Two marks. All',len(f6)*6,'columns lie in the same rank',len(basis),'space')
    put_csv('pairs.csv',[('pair','side','n','m','edges')]+manifest)
    def signature(g):
        return tuple(vects[tag].get(g,0) for tag in chosen)
    put_csv('differences.csv',[('mask','edges')+tuple(chosen)]
        +[(encode(g),edgelist(g))+signature(g) for g in catalogue(7) if any(signature(g))])
    return chosen,vects

# Convert from induced counts to subgraph counts without listing edge subsets.
@lru_cache(None)
def delete_one(g):
    a=Counter()
    for i,j in edges(g):
        t=list(g);t[i]^=1<<j;t[j]^=1<<i
        a[canon(tuple(t))]+=1
    return a
def subgraphs(v):
    x=Counter(v);z=Counter(v);k=0
    while x:
        k+=1
        w=Counter()
        for g,c in x.items():
            for h,a in delete_one(g).items():w[h]+=a*c
        assert all(a%k==0 for a in w.values())
        x={g:a//k for g,a in w.items() if a}
        z.update(x)
    return clean(z)

def classification(tags,F):
    V=[F[t] for t in tags]
    sub=[subgraphs(v) for v in V]
    D=set().union(*V)
    assert len(D)==456
    assert not any(g for w in sub for g in w if not connected_left(g,0))
    bare=sub[:38]
    def sr(M,i):
        return len(span([{k:v for k,v in c.items() if len(edges(k))==i} for c in M]))
    print('Bare projections in subgraph coordinates, m=9..14',[sr(bare,i)for i in range(9,15)])
    assert [sr(bare,i)for i in range(9,15)]==[4,7,11,10,5,1]
    print('Cumulative ranks for all switches, m=9..14',
          [len(span([{k:v for k,v in c.items() if len(edges(k))<=i} for c in sub])) for i in range(9,15)])

    data=[('mask','edges','connected','edge_list','status','witness_pair','induced_G_minus_H')]
    score=Counter()
    tallies=[]
    dim=0
    print('m total E-nullity fixed lost open projected-switch-rank')
    for m in range(22):
        G=[g for g in catalogue(7) if len(edges(g))==m]
        R=reduce_back(span(word_rows(G)))
        fixed={g for g,v in R.items() if len(v)==1}
        assert fixed.isdisjoint(D)
        if m<=6:
            assert all(not connected_left(g,0) or g in fixed for g in G)
        if m>=10:
            J=[g for g in G if connected_left(g,0)]
            dim+=len(J)-len(span(word_rows(J)))
        by=Counter()
        for g in G:
            if g in fixed:a='READ7'
            elif g in D:a='LOST'
            else:a='OPEN'
            u=next((i for i,w in enumerate(V) if g in w),None)
            lab,z=('','') if u is None else (tags[u],V[u][g])
            data.append((encode(g),m,int(connected_left(g,0)),edgelist(g),a,lab,z))
            by[a]+=1;score[a]+=1
        row=(m,len(G),len(G)-len(R),by['READ7'],by['LOST'],by['OPEN'],sr(V,m))
        print(*row)
        tallies.append(row)
    print('Total',dict(score))
    assert score==Counter(READ7=388,LOST=456,OPEN=200)
    assert dim==123
    put_csv('induced7.csv',data)
    put_csv('counts.csv',[('m','total','E_nullity','read7','lost','open','rank_on_block')]+tallies)
    with (HERE/'nine7.csv').open(encoding='utf-8-sig')as h:
        cert=list(csv.DictReader(h))
    assert all(int(r['vertices'])==7 for r in cert)
    assert len({int(r['mask'])for r in cert})==len(cert)==61
    nine=span([{j:int(r['c%d'%j]) for j in range(1,10)} for r in cert])
    assert len(nine)==6
    print('ACR-C00 nine-edge projection rank',len(nine),'sum of remaining upper bounds',dim)
    print('Uniformly recoverable dimension at cost <= 12 and length <= 11 at least',1253-dim-len(nine))
    print('At cost <= 11 at least',1253-dim-len(nine)-1)
    print('Full-record dimension at most',1253-len(tags))

def mul(p,q):
    return tuple(p[i]for i in q)
def hosts16():
    B=set()
    L=[]
    for i,p in enumerate(A4):
        B.update(((4+i,p[0]),(4+i,p[1])))
        for v in [(0,2,3,1),(1,2,0,3)]:
            B.add(tuple(sorted((4+i,4+A4.index(mul(p,v))))))
    for p in A4:
        L.append(p+tuple(4+A4.index(mul(p,q)) for q in A4))
    return 4,P4,B,L
def hosts20():
    B=[(4+i,i) for i in range(4)]
    for i,p in enumerate(A4):
        B.extend([(8+i,p[0]),(8+i,p[1]),(8+i,4+p[0]),(8+i,4+p[2])])
    L=[p+tuple(4+i for i in p)+tuple(8+A4.index(mul(p,q))for q in A4) for p in A4]
    return 4,P4,B,L
def blocks18():
    I=list(combinations(range(4),2))
    B=[]
    for i,(a,b) in enumerate(I):
        x=6+i;y=12+i
        B.extend([(x,4),(y,5),(x,a),(y,a),(x,b),(y,b)])
        for j,(u,v) in enumerate(I):
            if i==j:
                B.append((x,y))
                continue
            if len({u,v,a,b})==4:
                B.append((x,12+j))
                if i<j:
                    B.extend([(x,6+j),(y,12+j)])
            else:
                c=next(w for w in (a,b) if w in (u,v))
                t=(c,a+b-c,u+v-c,6-a-b-u-v+c)
                if sgn[t]==1:B.append((x,12+j))
    return B

def hosts18():
    I=list(combinations(range(4),2))
    L=[]
    for p in A4:
        index=[I.index(tuple(sorted([p[i],p[j]])))for i,j in I]
        L.append(p+(4,5)+tuple(h+v for h in (6,12)for v in index))
    return 6,C6,blocks18(),L

def certify_hosts(k,r,B,L):
    n=len(L[0]);f=from_edges(k,r)
    Q=from_edges(n,B)
    assert set(B).isdisjoint(r)
    assert passes(f)
    assert len(edges(Q))==len(B) and all(not x&((1<<k)-1) for x in Q[:k])
    for p,h in zip(A4,L):
        assert sorted(h)==list(range(n))
        assert h[:k]==p+tuple(range(4,k)) and relabel(Q,h)==Q
    alt=relabel(f,odd+tuple(range(4,k)))
    G,H=[from_edges(n,edges(Q)+edges(Y))for Y in (f,alt)]
    for g in (G,H):
        deg=min(map(int.bit_count,g))
        for i in range(deg):
            assert all(connected_left(g,sum(1<<x for x in v))for v in combinations(range(n),i))
    return G,H

def census(g):
    y=Counter()
    for J in combinations(range(len(g)),7):
        y[canon(relabel(g,J))]+=1
    return y

def explicit_pairs():
    records=[('pair','side','n','m','edges')]
    numbers=[('pair','mask','motif_edges','N_G','N_H','s_G','s_H')]
    for host in (hosts16,hosts18,hosts20):
        G,H=certify_hosts(*host())
        n=len(G)
        for letter,a in zip('GH',(G,H)):
            records.append((n,letter,n,len(edges(a)),edgelist(a)))
        print('Pair',n,'edges',len(edges(G)),'degrees',dict(Counter(x.bit_count()for x in G)),
              'connectivity',min(map(int.bit_count,G)),flush=True)
        if n==18:assert all(r.bit_count()==8 for r in G+H)
        U,V=census(G),census(H)
        S,T0=subgraphs(U),subgraphs(V)
        A=catalogue(7)
        print('Different induced counts',sum(U[g]!=V[g] for g in A),'different subgraph counts',
              sum(S.get(g,0)!=T0.get(g,0)for g in A))
        for g in A:
            a,b=U[g],V[g]
            x,y=S.get(g,0),T0.get(g,0)
            if a==b and x==y:continue
            numbers.append((n,encode(g),edgelist(g),a,b,x,y))
            if encode(g)in [1225344,1530432,1657128,1796192]:
                print('motif',encode(g),'N',a,b,'s',x,y)
    put_csv('examples.csv',records)
    put_csv('example-counts.csv',numbers)

if __name__=='__main__':
    print('Python',platform.python_version(),flush=True)
    classification(*switch_space())
    explicit_pairs()
    outputs()
