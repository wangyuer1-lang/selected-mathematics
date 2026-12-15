"""Test the transfer at p=0 against independent cut messages over a prime field."""
import networkx as nx
from collections import Counter
from math import comb,prod
P=1000003
def inv(x):
    assert x%P
    return pow(x,-1,P)
def add(U,V):return tuple((x+y)%P for x,y in zip(U,V))
def mul(U,V):
    a,b,c,d=U;x,y,z,w=V
    return a*x%P,(a*y+b*x)%P,(a*z+c*x)%P,(a*w+b*z+c*y+d*x)%P
zero=(0,0,0,0);one=(1,0,0,0)
def U(T,H):
    def at(v,p):
        R={1:one}
        for w in T[v]:
            if w==p:continue
            A,C=at(w,v);M={}
            for i,x in R.items():
                M[i]=add(M.get(i,zero),mul(x,C))
                for j,y in A.items():M[i+j]=add(M.get(i+j,zero),mul(x,y))
            R=M
        C=zero
        for i,x in R.items():C=add(C,mul(H[i],x))
        return R,C
    return at(0,None)[1]
def SD(G,d):
    T=nx.Graph(G)
    for v,w in G.edges:
        i=len(T);T.remove_edge(v,w)
        nx.add_path(T,[v]+list(range(i,i+d-1))+[w])
    return T
def Ctab(T):
    E=list(T.edges);ans=Counter()
    for mask in range(1,1<<len(T)):
        b=mask.bit_count();a=sum((mask>>i&1)*(mask>>j&1)for i,j in E)
        if a!=b-1:continue
        d=sum((mask>>i^mask>>j)&1 for i,j in E)
        ans[b,d]+=1
    return ans
def Ltab(G,Y,Z):
    def at(v,p):
        n=1;S=Y;B=0
        for w in G[v]:
            if w==p:continue
            k,r,c=at(w,v)
            n+=k;S=S*(Z+r)%P;B=(B+c+(Z-1)*r)%P
        return n,S,(S+B)%P
    L=Counter();Q=Counter()
    for v in G:
        for w in G[v]:
            k,r,c=at(v,w);L[k]+=r;Q[k]+=c
    return L,Q
def calc(G,d,R,S):
    n=len(G);T=SD(G,d);C=Ctab(G)
    r=list(range(2,d+1))
    r.append((R-(R**d-1)*inv(prod(R-t for t in r)))%P)
    def f(t):return prod(t-v for v in r)%P
    def D(t):return [f(t)*inv(t-v)%P for v in r]
    a=[inv(prod(t-v for v in r if t!=v)) for t in r]
    b=[(1-r[i]**d)*a[i]%P for i in range(d)]
    H=[None]
    for k in range(len(T)):
        w=[pow(t,k,P) for t in r]
        def U0(t):return (pow(t,k,P)-sum(w[i]*a[i]*q for i,q in enumerate(D(t))))%P
        H.append((sum(w[i]*b[i] for i in range(d))%P,U0(R),U0(S),0))
    x=pow(R,d,P);y=pow(S,d,P)
    p=(f(R)-x+1)%P;z=(f(S)-y+1)%P
    assert p==0 and len(set(r))==d
    A=(f(R)-f(S))*inv(R-S)%P
    B=((1-y)*p-(1-x)*z)*inv(R-S)%P
    V=U(T,H)[3]-2*(n-1)*A-(n-1)*(n-2)*B
    for w,m in C:
        if not m:continue
        V+=C[w,m]*(m*A+(n-w-m)*B)*(pow(x,w-1,P)*pow(p,m-1,P)+pow(y,w-1,P)*pow(z,m-1,P))
    L,Q=Ltab(G,y,z)
    rhs=sum(pow(x,n-1-i,P)*((1-y-z)*L[i]+Q[i+1]-Q[i]) for i in range(n))
    assert (y*(R-S)*V-rhs)%P==0,(n,d,R,S,y,z,V,rhs)
ct=Counter()
for n in range(2,10):
    for G in nx.nonisomorphic_trees(n):
        for d in range(2,9):
            for R,S in [(17,31),(23,37)]:calc(G,d,R,S);ct[d]+=1
print(ct,sum(ct.values()))
assert sum(ct.values()) == 1316
print("PASS: transfer")
