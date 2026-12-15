"""Produce or recheck all 388 fixed linear formulas using 7-letter prefixes."""
from check import *
from math import gcd

def generate():
    rows=[('mask','word','numerator','denominator')]
    n=0
    for m in range(22):
        G=[g for g in catalogue(7) if len(edges(g))==m]
        B=defaultdict(dict)
        for j,g in enumerate(G):
            for w,t in words(g).items():B[w][j]=t
        k=len(G)
        R={}
        for w in sorted(B,key=lambda w:(len(B[w]),w)):
            v={**B[w],k+w:1}
            while min(v)<k:
                i=min(v)
                if i not in R:
                    R[i]=primitive(v)
                    break
                v=sub(v,R[i],i)
        reduce_back(R)
        for i,a in sorted(R.items()):
            if sum(j<k for j in a)!=1:continue
            n+=1
            V=Counter()
            for j,x in sorted(a.items()):
                if j==i:continue
                w=j-k
                d=gcd(a[i],x)
                rows.append((encode(G[i]),format(w,'07o'),x//d,a[i]//d))
                for l,c in B[w].items():V[l]+=c*x
            assert clean(V)=={i:a[i]}
    assert n==388
    print(n,'formulas with',len(rows)-1,'terms.')
    with (HERE/'induced7.csv').open(encoding='utf-8-sig')as h:
        assert {int(r['mask']) for r in csv.DictReader(h) if r['status']=='READ7'}=={r[0] for r in rows[1:]}
    put_csv('read7.csv',rows)
    outputs()
if __name__=='__main__':generate()
