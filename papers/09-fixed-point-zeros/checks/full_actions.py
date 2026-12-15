"""Uncolored graph checks for the graph closure theorem."""
from collections import Counter, defaultdict
from itertools import combinations, product, permutations
from math import factorial


def add(G,i,j):
    assert i!=j
    G[i] |= 1<<j
    G[j] |= 1<<i


def bits(x):
    while x:
        b=x&-x
        yield b.bit_length()-1
        x-=b


def enumerate_group(G):
    """Exhaust all adjacency-preserving maps; no coordinates or generators given."""
    n=len(G)
    colors=[x.bit_count() for x in G]
    while True:
        keys=[(colors[i],tuple(sorted(colors[j] for j in bits(G[i])))) for i in range(n)]
        labels={k:i for i,k in enumerate(sorted(set(keys)))}
        new=[labels[k] for k in keys]
        if new==colors:
            break
        colors=new
    # A common-neighbor count is also invariant for every pair.
    classes=defaultdict(int)
    rel=[{} for _ in G]
    code=[]
    for i in range(n):
        classes[colors[i]] |= 1<<i
        row=[((G[i]>>j)&1,(G[i]&G[j]).bit_count()) for j in range(n)]
        code.append(row)
        for j,v in enumerate(row):
            rel[i][v]=rel[i].get(v,0)|(1<<j)
    mapping=[-1]*n
    def extend(todo):
        if not todo:
            yield tuple(mapping)
            return
        a=min(todo,key=lambda x:todo[x].bit_count())
        choices=todo[a]
        for b in bits(choices):
            mapping[a]=b
            new={}
            for i,s in todo.items():
                if i==a:
                    continue
                t=s&rel[b].get(code[a][i],0)&~(1<<b)
                if not t:
                    break
                new[i]=t
            else:
                yield from extend(new)
        mapping[a]=-1
    yield from extend({i:classes[colors[i]] for i in range(n)})


def decorated(n,r):
    """Anchor one pair at each position of a subdivided path."""
    m=n*(r+1)
    w0,path=2*m,2*m+4*n
    G=[0]*(4*m+4*n)
    for i in range(n):
        for a,b in product(range(2),repeat=2):
            v=w0+4*i+2*a+b
            add(G,v,2*i+a)
            add(G,v,2*((i+1)%n)+b)
            for k in range(r):
                add(G,v,2*(n+r*i+k)+(a^b))
    for i in range(m):
        add(G,path+2*i,2*i)
        add(G,path+2*i,2*i+1)
    for j in range(2*m-2):
        add(G,path+j,path+j+1)
    add(G,path,len(G)-1)
    return G


def extension(n,m):
    G=[0]*(2*n*m)
    for i,j in product(range(n*m),repeat=2):
        if i//m!=j//m or (i-j)%m in (1,m-1):
            add(G,i,n*m+j)
    return G


def paired_cycle():
    """C_5 with a copy of K_2 in each fiber."""
    G=[0]*10
    for i,j in combinations(range(10),2):
        if ((i//2)-(j//2))%5 in (0,1,4):
            add(G,i,j)
    return G


def hist(group):
    return Counter(sum(i==x for i,x in enumerate(g)) for g in group)


def value(c,x):
    return sum(v*x**k for k,v in c.items())


def trace_power(a,b,c,d,n):
    # Cayley-Hamilton recursion for power sums.
    prev,cur=2,a+d
    for _ in range(1,n):
        prev,cur=cur,(a+d)*cur-(a*d-b*c)*prev
    return cur


def check():
    for n,r in [(3,4),(4,4),(5,5),(6,4)]:
        G=decorated(n,r)
        group=list(enumerate_group(G))
        assert len(group)==2**n
        assert {len({g[i] for g in group}) for i in range(len(G))}=={1,2,4}
        H=hist(group)
        for z in (-3,-2,-1,0,1,2,3,4):
            T=trace_power(z**(2*r+6),z*z,1,z**(2*r),n)
            assert value(H,z)==z**(2*n*(r+1))*T
        print("Pair construction, n, r, order",n,r,len(group))
    m,n=5,3
    G=extension(n,m)
    group=list(enumerate_group(G))
    assert len(group)==2*(2*m)**n*factorial(n)
    assert len({g[0] for g in group})==len(G)
    H=hist(group)
    # P_S3(h) = h^3 + 3h + 2, h=K/(2m).
    for z in range(-3,5):
        K=z**(2*m)+m*z*z+m-1
        assert value(H,z)==K**3+3*K*(2*m)**2+8*(2*m)**3
    print("Matched blocks, vertices, group order",len(G),len(group))
    G=paired_cycle()
    group=list(enumerate_group(G))
    assert len(group)==320
    H=hist(group)
    for z in range(-3,5):
        K=z**2+1
        assert value(H,z)==K**5+5*K*16+4*32
    print("Lexicographic product, vertices, group order",len(G),len(group))


if __name__ == "__main__":
    check()
