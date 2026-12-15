"""Build the pair with first separation at order three. Exact verification, standard library."""
from collections import Counter
from itertools import product,permutations,combinations
from pathlib import Path
from fractions import Fraction
from math import prod,comb
import platform,random,sys

H=((1,0),(0,1),(1,2),(1,1))
A=((1,0),(0,1),(2,2))
def dot(a,r):return (a[0]*r[0]+a[1]*r[1])%3
C=[[dot(a,w) for w in H] for a in A]
S=[[i for i in range(4) if c[i]] for c in C]
Y=list(product(range(3),repeat=3))
match=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
colour={e:j for j,m in enumerate(match) for e in m}
def root(x,r):
    if x[0]<0:x,r=tuple(-u for u in x),tuple(-v%3 for v in r)
    return ('R',x,r)
def TT(i,u):return ('T',i,u)
def PP(i,e):return ('P',i,e)
def QQ(a,y):return ('Q',a,y)
def WW(k):return ('W',k)
def roots(eps):
    return [root(x,r) for x in product((1,-1),repeat=4) if x[0]==1 and prod(x)==eps
        for r in product(range(3),repeat=2)]

def build(eps):
    V={}
    def add(u,v):
        assert u!=v and v not in V.setdefault(u,set())
        V[u].add(v)
        V.setdefault(v,set()).add(u)
    for i in range(4):
        for j in range(3):add(TT(i,j),TT(i,j+1))
        for e in colour:
            for j in e:add(PP(i,e),TT(i,j))
    for a in range(3):
        for y in Y:
            for i,label in zip(S[a],y):
                for e in match[label]:add(QQ(a,y),PP(i,e))
            for v in roots(eps):
                _,x,r=v
                k=sum(C[a][i]*x[i]*b for i,b in zip(S[a],y))%3
                if k==dot(A[a],r):add(QQ(a,y),v)
    assert len(V)==157
    for v in list(V):
        if v[0]=='R':
            assert len(V[v])==27
            extra=26
        elif v[0]=='Q':
            assert len(V[v])==18
            extra=40+2*v[1]-18
        elif v[0]=='P':
            assert len(V[v])==(29 if v[1]==3 else 20)
            extra=24+3*v[1]-len(V[v])
        else:extra=5*v[1]
        for k in range(extra):add(v,WW(k))
    for p,q in combinations(range(26),2):add(WW(p),WW(q))
    seen={WW(0)}
    todo=list(seen)
    while todo:
        new=V[todo.pop()]-seen
        todo.extend(new)
        seen.update(new)
    assert seen==set(V) and len(V)==183
    print('parity',eps,'V E',len(V),sum(map(len,V.values()))//2,
          'min auxiliary degree',min(len(V[WW(i)]) for i in range(26)))
    return V

def dump(V,name):
    ids={v:i for i,v in enumerate(sorted(V))}
    edge=sorted((ids[u],ids[v]) for u in V for v in V[u] if ids[u]<ids[v])
    contents={'edges':'# vertices 0 through 182, one undirected edge per line\n'+
              ''.join(f'{i} {j}\n' for i,j in edge),
              'tsv':'id\tdegree\trole_and_parameters\n'+
              ''.join(f'{i}\t{len(V[v])}\t{v!r}\n' for v,i in ids.items())}
    for ext,s in contents.items():
        fn=Path(__file__).resolve().parent/(name+'.'+ext)
        assert fn.read_text(encoding='utf-8')==s

def change(v,i,pair):
    def swap(j):return sum(pair)-j if j in pair else j
    beta=(2*colour[pair])%3
    kind=v[0]
    if kind=='W':return v
    _,j,u=v
    if kind=='T':return TT(i,swap(u)) if j==i else v
    if kind=='P':
        if j!=i:return v
        e=tuple(sorted(map(swap,u)))
        assert colour[e]==(beta-colour[u])%3
        return PP(i,e)
    if kind=='Q':
        return QQ(j,tuple((beta-b)%3 if l==i else b for l,b in zip(S[j],u)))
    x,r=j,u
    return root(tuple(-b if l==i else b for l,b in enumerate(x)),
                tuple((b-x[i]*beta*h)%3 for b,h in zip(r,H[i])))

def word(V,order):
    seen=set()
    out=[]
    for v in order:
        out.append(len(seen & V[v]))
        seen.add(v)
    return tuple(out)

def check_switch(V,U):
    rng=random.Random(183)
    for i in range(4):
        for pair in colour:
            f={v:change(v,i,pair) for v in V}
            assert set(f.values())==set(U)
            assert all(change(w,i,pair)==v for v,w in f.items())
            block={TT(i,j) for j in range(4)}
            for v in V:
                ignore=block if v in block else set()
                assert {f[w] for w in V[v]-ignore}==U[f[v]]-ignore
            for order in permutations(range(4)):
                if set(order[:2])!=set(pair):continue
                perm=list(V)
                rng.shuffle(perm)
                it=iter(order)
                perm=[TT(i,next(it)) if v in block else v for v in perm]
                assert word(V,perm)==word(U,[f[v] for v in perm])
    for v in V:
        if v[0]!='R':
            assert any(all(change(v,i,pair)==v for pair in colour) for i in range(4))
    for z in product(range(3),repeat=2):
        i=next(i for i,w in enumerate(H) if dot(z,w)==0)
        for x in product((1,-1),repeat=4):
            if prod(x)!=1:continue
            for r in product(range(3),repeat=2):
                for pair in colour:
                    b=(2*colour[pair])%3
                    r2=tuple((v-x[i]*b*h)%3 for v,h in zip(r,H[i]))
                    assert dot(z,r)==dot(z,r2)
    print('24 involutions off the active path, 96 full words and all order-two frequency pairs passed')

tests=((-1,1),(2,1),(0,0))
B=((2,0,0),(0,2,0),(2,0,2))
inv2=((1,0,0),(0,1,0),(-1,0,1)) # twice the inverse
def check_tags(V):
    # Each possible role interval must be disjoint from the requested values of other roles.
    # A false pair vertex has up to 2 terminal and 1 Q neighbours later.
    # A false terminal has up to 2 path neighbours and 1 pair neighbour later.
    # At the Q slot, the only later vertex is R.
    for v,nb in V.items():
        d=len(nb)
        assert (d==53)==(v[0]=='R')
        for a in range(3):
            for value in [d,d-1]:
                if value==39+2*a:assert v[:2]==('Q',a) and value==d-1
        drop={'W':10,'R':1,'Q':7,'P':3,'T':3}[v[0]]
        for i in range(4):
            for value in range(d-drop,d+1):
                if value==23+3*i:assert v[:2]==('P',i)
                if 2+5*i<=value<=5+5*i:assert v[:2]==('T',i)
    for a in range(3):
        for i in S[a]:
            for later_bits in product(range(3),repeat=1):
                y=[0]*3
                y[S[a].index(i)]=later_bits[0]
                q=QQ(a,tuple(y))
                out=Counter()
                for e in colour:
                    p=PP(i,e)
                    if p not in V[q]:continue
                    for u,w in permutations(range(4),2):
                        x,z=TT(i,u),TT(i,w)
                        val=(len(V[x]-{z,p,q})-3-5*i,len(V[z]-{p,q})-3-5*i)
                        out[val]+=1
                assert sum(out.values())==24
                assert [out[t] for t in tests]==[b[later_bits[0]] for b in B]
    print('role bounds and local response matrix',B)

def suffix_event(V,eps):
    # Count raw ordered suffix triples directly from the graph.
    # The fixed suffix length is 11 including the final root.
    tails=((5,4,23,15,14,29,20,19,32,39,53),
           (10,9,26,12,14,29,17,19,32,41,53),
           (2,4,23,7,9,26,17,19,32,43,53))
    def count(order):
        want=tails[a]
        if len(order)==len(want):return 1
        i=len(want)-1-len(order)
        return sum(count(order|{u}) for u in V if u not in order
                   and len(V[u]-order)==want[i])
    joint=0
    for r in V:
        if len(V[r])!=53:continue
        choices=[]
        for a in range(3):
            q=count({r})
            assert q in [0,8]
            choices.append(q)
        joint+=prod(choices)
    print('raw joint event numerator',joint,'denominator 183*((182)_10)^3')
    assert joint==(1536 if eps==1 else 0)

def check_witness(V,eps):
    # The integer pair (a,b) denotes a+b*w with w^2=-1-w.
    def mul(x,y):
        a,b=x
        c,d=y
        return a*c-b*d,a*d+b*c-b*d
    basis=((1,0),(0,1),(-1,-1))
    total=[0,0]
    cases=0
    for v in roots(eps):
        full=(1,0)
        for a in range(3):
            obs={t:sum(prod(B[i][b] for i,b in zip(t,y))
                    for y in Y if QQ(a,y) in V[v]) for t in Y}
            score=[0,0]
            for y in Y:
                cnt=sum(prod(inv2[b][i] for b,i in zip(y,t))*obs[t] for t in Y)
                assert cnt==8*int(QQ(a,y) in V[v])
                cases+=1
                phase=sum(C[a][i]*b for i,b in zip(S[a],y))%3
                for l in range(2):score[l]+=basis[phase][l]*cnt
            den=8*9
            assert all(b%den==0 for b in score)
            full=mul(full,tuple(b//den for b in score))
        assert full==(int(len(set(v[1]))==1),0)
        total=[u+w for u,w in zip(total,full)]
    assert total==([9,0] if eps==1 else [0,0])
    print('decoded',cases,'root-Q incidences, contracted L3',Fraction(total[0],len(V)))

if __name__=='__main__':
    print('Python',platform.python_version())
    V=build(1)
    U=build(-1)
    dump(V,'plus')
    dump(U,'minus')
    check_switch(V,U)
    for G,eps in ((V,1),(U,-1)):
        check_tags(G)
        check_witness(G,eps)
        suffix_event(G,eps)
    print('All checks passed.')
