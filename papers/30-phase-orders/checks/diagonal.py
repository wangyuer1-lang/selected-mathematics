"""Compare direct root-of-unity phase products to the component formula."""
from itertools import product
from collections import defaultdict

def conjugate(v):
    return tuple(-x%4 for x in v)

def predicted(v,p,k):
    left={i for i,a in enumerate(v) if a%2}
    components=0
    while left:
        stack=[left.pop()]
        components+=1
        while stack:
            i=stack.pop()
            new={j for j in left if p[i]+p[j]<=k}
            left-=new
            stack.extend(new)
    return 2**max(0,components-1)

def main():
    for p in [(3,5,7),(4,4,4),(3,3,4,6)]:
        trials=0
        for k in range(max(p),sum(p[-2:])+1):
            rel=[a for a in product(*(range(-k//m-1,k//m+1) for m in p))
                 if 0<sum(m*abs(x) for x,m in zip(a,p))<=k]
            grouped=defaultdict(set)
            for v in product(range(4),repeat=len(p)):
                obs=tuple((1,0,-1,0)[sum(x*y for x,y in zip(v,r))%4] for r in rel)
                grouped[obs].add(min(v,conjugate(v)))
                trials+=1
            for vv in grouped.values():
                for v in vv:
                    assert len(vv)==predicted(v,p,k)
        print(p,"phase and order pairs",trials,"generic",max(p)+min(p),"uniform",sum(p[-2:]))
if __name__=='__main__':
    main()
