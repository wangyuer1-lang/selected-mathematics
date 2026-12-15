"""Direct modulo-30 audit of the small minimum, with no symmetry on the digits."""
import json
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path

U=range(30)
nb=[sum(1<<y for y in U if gcd(y-x,30)==1) for x in U]
allbits=(1<<30)-1
# A report is three lists of residue counts modulo 6,10,15.
# Each four-bit field holds at most eight, so there are no carries.
basis=[sum(1<<(4*(offset+x%n))for n,offset in ((6,0),(10,6),(15,16)))for x in U]

def serving_layers(part,size):
    need=sum(1<<x for x in U if x%2!=part)
    out=[]
    for T in combinations(range(part,30,2),size):
        hit=0
        for x in T:hit|=nb[x]
        if hit==need:
            out.append((sum(1<<x for x in T),sum(basis[x]for x in T)))
    return out

def shortest(A):
    # Enumerate simple paths, rooting at the least vertex of each possible cycle.
    best=10
    def dfs(s,x,n,left,hit):
        nonlocal best
        if n>=best:return
        if n>=6 and hit==allbits and nb[x]>>s&1:
            best=n
            return
        z=nb[x]&left
        while z and best>6:
            y=(z&-z).bit_length()-1
            z^=1<<y
            dfs(s,y,n+1,left^(1<<y),hit|nb[y])
    while A.bit_count()>=6 and best>6:
        s=(A&-A).bit_length()-1
        A^=1<<s
        dfs(s,s,1,A,nb[s])
    return best if best<=8 else 0

def audit():
    out={}
    for n in range(6,9):
        counted=groups=0
        hist=Counter()
        for size in range(3,n-2):
            # The report determines parity sizes. Both orders are tested.
            layers0=serving_layers(0,size)
            layers1=serving_layers(1,n-size)
            first={}
            classes={}
            for A,L in layers0:
                for B,R in layers1:
                    mask=A|B
                    key=L+R
                    if key in first:
                        found=shortest(mask)
                        if key not in classes:classes[key]=shortest(first[key])
                        assert found==classes[key],(mask,first[key])
                        hist[found]+=1
                    else:first[key]=mask
            counted+=len(layers0)*len(layers1)
            groups+=len(first)
        assert counted-groups==sum(hist.values())
        out[str(n)]=dict(serving_supports=counted,reports=groups,
                         nonfirst_by_cycle_length={str(k):v for k,v in sorted(hist.items())})
    return out
if __name__=='__main__':
    data=audit()
    print('Direct audit',data)
    assert data==json.loads((Path(__file__).resolve().parent/'expected'/'unitary.json').read_text(encoding='utf8'))['audit']
