"""Compute both actual component lists and directly count induced six-cycles."""
from lower import canon, relabel, connected_rows, unpack
from collections import Counter
from functools import lru_cache
from pathlib import Path
from math import gcd
from csv import DictReader
from itertools import combinations

@lru_cache(None)
def pieces0(g):
    n=len(g)
    V=(1<<n)-1
    out=[]
    while V:
        C=V&-V
        while True:
            D=C
            for i,r in enumerate(g):
                if C>>i&1:D|=r
            if C==D:break
            C=D
        V&=~C
        out.append(canon(relabel(g,[i for i in range(n) if C>>i&1])))
    return tuple(sorted(out))
@lru_cache(None)
def removed(h):
    A=Counter()
    for i,r in enumerate(h):
        for j in range(i):
            if (r>>j)&1:
                L=list(h)
                L[i]^=1<<j
                L[j]^=1<<i
                A[pieces0(tuple(L))]+=1
    return list(A.items())
def reduced(data):
    v=Counter()
    for g,a in data.items():v[(g,)]+=a
    w=Counter()
    for d in range(1,17):
        if not v:break
        for q,a in v.items():
            if a:
                for g in q:w[g]+=a
        t=Counter()
        for q,a in v.items():
            if not a:continue
            for i,h in enumerate(q):
                for z,b in removed(h):t[tuple(sorted(q[:i]+z+q[i+1:]))]-=a*b
        assert all(a%d==0 for a in t.values())
        v={q:a//d for q,a in t.items()if a}
    assert not v
    a={g:c for g,c in w.items()if c}
    print('total',len(a),'gcd',gcd(*a.values()),'counts',Counter(map(len,a)),'parts',sum(x for x in a.values() if x>0),sum(-x for x in a.values() if x<0),'sizes',sum(len(g)*x for g,x in a.items()if x>0),sum(-len(g)*x for g,x in a.items()if x<0), 'largest',max(map(abs,a.values())),flush=True)
    return a

def read_data(fn):
    d={}
    with (Path(__file__).resolve().parent/fn).open(encoding='utf-8-sig')as f:
        for row in DictReader(f):
            n,m,a=map(int,[row['vertices'],row['mask'],row['coefficient']])
            assert 1<=n<=9 and a and 0<=m<1<<(n*(n-1)//2)
            g=unpack(n,m)
            assert max(map(int.bit_count,g))<=4 and connected_rows(g) and g==canon(g) and g not in d
            d[g]=a
    return d
def sixcycles(g):
    total=0
    for t in combinations(range(len(g)),6):
        m=sum(1<<v for v in t)
        if all((g[v]&m).bit_count()==2 for v in t):
            total+=int(connected_rows(relabel(g,t)))
    return total
def check():
    orig=read_data('witness.csv')
    parts=read_data('components.csv')
    assert reduced(orig)==parts
    def values(s):
        groups=[(g,s*a)for g,a in parts.items()if s*a>0]
        y=(len(groups),sum(c for g,c in groups),sum(len(g)*c for g,c in groups),
           sum(sum(map(int.bit_count,g))*c for g,c in groups)//2,
           sum(sixcycles(g)*c for g,c in groups))
        print('side',s,'types / components / vertices / edges / induced six-cycles',y,flush=True)
        return y
    a,b=values(1),values(-1)
    assert a==(4056,1564905,13515090,16186062,319052)
    assert b==(4019,1564689,13515090,16186062,319048)
if __name__=='__main__':check()
