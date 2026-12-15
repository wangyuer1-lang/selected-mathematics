"""Independent finite tests accompanying Nilpotent. No nonstandard packages."""
from itertools import combinations_with_replacement, product
from collections import deque,Counter
from pathlib import Path
from math import prod,comb
import json,sys

def table(x,y):
    # UT4(F2). Bits correspond to 12,23,34,13,24,14.
    a,b,c,d,e,f=[(x>>i)&1 for i in range(6)]
    p,q,r,s,t,u=[(y>>i)&1 for i in range(6)]
    return x^y^(a*q<<3)^(b*r<<4)^((a*t^d*r)<<5)
P=range(64)
M=[[table(x,y)for y in P]for x in P]
inv=[row.index(0)for row in M]
def comm(x,y):return M[M[x][y]][M[inv[x]][inv[y]]]
def generated(items):
    gs=set(items)
    seen={0}
    q=[0]
    while q:
        t=q.pop()
        for g in gs:
            z=M[t][g]
            if z not in seen:seen.add(z);q.append(z)
    return frozenset(seen)
def ut():
    assert all(M[M[a][b]][c]==M[a][M[b][c]]for a,b,c in product(P,repeat=3))
    assert all(M[a][inv[a]]==M[inv[a]][a]==0 for a in P)
    gammas=[frozenset(P)]
    while len(gammas[-1])>1:
        gammas.append(generated(comm(a,b)for a in P for b in gammas[-1]))
    assert list(map(len,gammas))==[64,8,2,1]
    # Each normal extension of index two is obtained by adjoining
    # a coset representative normalizing the subgroup and squaring into it.
    layers=[{frozenset([0])}]
    links=[]
    for i in range(6):
        new=set()
        for H in layers[-1]:
            seen=set(H)
            count=0
            for a in P:
                if a in seen:continue
                coset={M[a][h]for h in H}
                seen.update(coset)
                if M[a][a] not in H or coset!={M[h][a] for h in H}:continue
                U=H|coset
                assert len(U)==2*len(H) and U==generated(U)
                count+=1
                new.add(U)
            assert count
            links.append(count)
        layers.append(new)
    subs=set.union(*layers)
    # Check completeness without assuming normality of arbitrary inclusions.
    for H in subs:
        gens=[]
        A=frozenset([0])
        for x in sorted(H):
            if x not in A:
                gens.append(x)
                A=generated(gens)
        assert A==H
        assert all(generated(gens+[a])in subs for a in P)
    def bit(x,i):return (x>>i)&1
    def diff(row,a):return tuple(row[M[a][g]]^row[g]for g in P)
    f=tuple(bit(x,5)for x in P)
    first=set()
    second=set()
    for a in P:
        d=diff(f,a)
        first.add(d)
        assert d==tuple(bit(a,5)^(bit(a,0)&bit(g,4))^(bit(a,3)&bit(g,2))for g in P)
        for b in P:
            dd=diff(d,b)
            second.add(dd)
            assert dd==tuple((bit(a,0)&(bit(b,4)^(bit(b,1)&bit(g,2))))^(bit(a,3)&bit(b,2))for g in P)
    third={diff(dd,t)for dd in second for t in P}
    assert third=={(0,)*64,(1,)*64}
    assert all(diff(z,g)==(0,)*64 for z in third for g in P)
    # Verify the triple formula on every a,b,d. Constancy in g was checked above.
    for d in first:
        for b in P:
            f2=diff(d,b)
            assert all((f2[t]^f2[0])==((d[16]^d[0])&bit(b,1)&bit(t,2))for t in P)
    H=frozenset(P)
    sizes=[64]
    for j in (2,4,5):
        assert all(bit(M[a][b],j)==bit(a,j)^bit(b,j)for a,b in product(H,repeat=2))
        H=frozenset(a for a in H if not bit(a,j))
        assert H in subs
        sizes.append(len(H))
    assert sizes==[64,32,16,8]
    assert diff(diff(f,1),2)==tuple(bit(g,2)for g in P)
    assert diff(f,1)==tuple(bit(g,4)for g in P)
    return dict(lower=list(map(len,gammas)),subgroups=[len(v)for v in layers],
                normal_extensions=sum(links),proper_subgroups=len(subs)-1,
                differences=[len(first),len(second),len(third),1],chain=sizes)

def octagon():
    u=[4,8,0,0,-4,-8,0,0]
    x,y=([10+s*(-1)**e+t for e in range(2)for t in u]for s in (1,-1))
    act=[[8*((i//8)^e)+(a+(-1)**e*(i%8))%8 for i in range(16)]for e in range(2)for a in range(8)]
    assert all(sorted(q)==list(range(16))and y!=[x[t]for t in q]for q in act)
    counts=[]
    witness=None
    for k in range(1,6):
        n=d=0
        for rest in combinations_with_replacement(range(16),k-1):
            seq=(0,)+rest
            a,b=(sum(prod(r[t[i]]for i in seq)for t in act)for r in (x,y))
            n+=1
            if a!=b:
                d+=1
                if witness is None:witness=[list(seq),a,b]
        assert n==comb(14+k,k-1)and (d>0)==(k==5)
        counts.append([k,n,d])
    assert witness==[[0,0,0,0,1],4632352,4656928]
    return dict(x=x,y=y,first=witness,moments=counts)

def bvspan(A):
    v={0}
    for a in A:v|={x^a for x in v}
    return frozenset(v)

def bspaces(n):
    seen={frozenset({0})}
    for x in range(1,1<<n):
        seen.update(bvspan(list(H)+[x])for H in list(seen))
    return sorted(seen,key=len,reverse=True)

def bilinear():
    # Check every beta:F2^2 x F2^2 -> F2^2 and every
    # linear space of 2 by 2 matrices over F2.
    U=bspaces(2);A=bspaces(4)
    def mv(m,x):
        return ((m&3)if x&1 else 0)^((m>>2)if x&2 else 0)
    def rank(n):return n.bit_length()-1
    for B in A:
        lhs=min(2-rank(len(K))+rank(len(bvspan(mv(m,x)for x in K for m in B)))for K in U)
        assert lhs*len(B)<=4*sum(rank(len({mv(m,x)for x in range(4)})) for m in B)
    pivots=Counter()
    for a,b in product(range(16),repeat=2):
        grid=[[mv((a if x&1 else 0)^(b if x&2 else 0),y)for y in range(4)]for x in range(4)]
        rows=list(map(set,grid))
        choices=[]
        for D in rows:
            for X,Y in product(U,repeat=2):
                if all(grid[x][y]in D for x in X for y in Y):
                    choices.append(4-rank(len(X))-rank(len(Y)))
        r=min(choices)
        assert r<=4*rank(len(bvspan(q for row in grid for q in row)))
        pivots[r]+=1
    return dict(matrix_spaces=len(A),pivot_costs=sorted(pivots.items()))

def mixed():
    # All subgroups of Hom(C4 x C2,C4 x C2), using their functions as tuples.
    def add(x,y):return ((x+y)&3)|((x^y)&4)
    def mul(x,k):
        u=0
        for _ in range(k):u=add(u,x)
        return u
    elems=range(8)
    def subgroups(els,op,zero):
        groups={frozenset([zero])}
        for x in els:
            for H in list(groups):
                if x in H:continue
                g=zero;B=set(H)
                for j in range(3):
                    g=op(g,x);B.update(op(g,t)for t in H)
                groups.add(frozenset(B))
        return groups
    sub=subgroups(elems,add,0)
    maps=[tuple(add(mul(i,g&3),mul(j,g>>2))for g in elems)for i in elems for j in (0,2,4,6)]
    fam=subgroups(maps,lambda a,b:tuple(add(x,y)for x,y in zip(a,b)),(0,)*8)
    def l(S):return len(S).bit_length()-1
    for B in fam:
        best=3
        for H in sub:
            im={f[t]for f in B for t in H}
            best=min(best,3-l(H)+min(l(D)for D in sub if im<=D))
        assert best*len(B)<=4*sum(l(set(f))for f in B)
    return dict(subgroups=len(sub),homomorphisms=len(maps),matrix_families=len(fam))

def waring():
    # The rank-one 3 by 3 tensors over F2 have diameter 3. Compare
    # the shortest-sum histogram with the ranks of all 512 matrices.
    vals={sum(y<<(3*i) for i in range(3)if x&(1<<i))for x,y in product(range(8),repeat=2)}
    steps={0:0}
    q=deque([0])
    while q:
        x=q.popleft()
        for y in vals:
            if (x^y)not in steps:steps[x^y]=steps[x]+1;q.append(x^y)
    assert len(steps)==512
    assert all(len(bvspan([(x>>(3*i))&7 for i in range(3)]))==1<<k for x,k in steps.items())
    return sorted(Counter(steps.values()).items())

def main():
    if not __debug__:raise RuntimeError('run with assertions enabled')
    z=dict(ut4=ut(),octagon=octagon(),bilinear=bilinear(),mixed=mixed(),waring=waring())
    file=Path(__file__).resolve().parent/'expected'/'nilpotent.json'
    s=json.dumps(z,sort_keys=True,indent=2)+'\n'
    assert file.read_text(encoding='utf-8')==s
    print('PASS',z)
if __name__=='__main__':main()
