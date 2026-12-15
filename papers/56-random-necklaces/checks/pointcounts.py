"""Point-count checks in exact arithmetic. No external packages or file writes.
Cyclic resultants are computed as determinants of multiplication modulo X^m-1.
Integer coefficients throughout are in ASCENDING order unless a0..ag is specified.
"""
from fractions import Fraction as Q
from math import gcd


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def determinant(matrix):
    n=len(matrix)
    if n==0:
        return 1
    A=[list(x) for x in matrix]
    if any(len(row)!=n for row in A):
        raise ValueError("matrix must be square")
    prev=sign=1
    for j in range(n-1):
        r=next((k for k in range(j,n) if A[k][j]),None)
        if r is None:
            return 0
        if r!=j:
            A[r],A[j]=A[j],A[r]
            sign=-sign
        pivot=A[j][j]
        for i in range(j+1,n):
            for k in range(j+1,n):
                num=A[i][k]*pivot-A[i][j]*A[j][k]
                A[i][k],rem=divmod(num,prev)
                require(not rem,"fraction-free elimination")
            A[i][j]=0
        prev=pivot
    return sign*A[-1][-1]


def resultant(f,m):
    v=[sum(f[j::m]) for j in range(m)]
    # det(multiplication by f) is Res(X^m-1,f); reverse the arguments.
    return (-1)**(m*(len(f)-1))*determinant([[v[(i-j)%m] for j in range(m)] for i in range(m)])


def case(g,q,eps):
    if g==7:
        a=[1,0,-1,1,q,q*q+2-2*eps,q*q+1,3*q*q+1+eps*2*(q*q+1)]
    elif g==8:
        require(q%2==1,"odd q required")
        a=[1,0,q,0,q*q+1,-eps*((q+1)//2),q**3,eps*((q**3+1)//2),2*q**4-q**3+q*q-q+1]
    else:
        raise ValueError("the two examples have g=7 or 8")
    P=[a[j]*q**(g-j) for j in range(g)]+a[::-1]
    return a,P


def trace(a,q):
    g=len(a)-1
    B=[[2],[0,1]]
    for j in range(2,g+1):
        b=[0]+B[-1]
        for k,x in enumerate(B[-2]):
            b[k]-=q*x
        B.append(b)
    out=[a[-1]]+[0]*g
    for i,x in enumerate(a[:-1]):
        for j,c in enumerate(B[g-i]):
            out[j]+=x*c
    return out


def check_concrete():
    out=[]
    for g,q,nodes in [(7,5,[Q(-89,20),-4,-3,-1,0,3,4,Q(22,5)]),
                      (8,9,[-6,Q(-21,4),-4,-2,0,2,4,Q(21,4),6])]:
        records=[]
        require(all(t*t<=4*q for t in nodes) and nodes==sorted(set(nodes)),"Weil interval")
        for eps in (1,-1):
            a,P=case(g,q,eps)
            h=trace(a,q)
            require(gcd(P[g],q)==1 and P[-1]==1,"ordinary central coefficient")
            # Check trace identity at > 2g nonzero arguments independently.
            for x in range(1,2*g+3):
                direct=sum(v*x**i for i,v in enumerate(P))
                converted=x**g*sum(v*(x+Q(q,x))**i for i,v in enumerate(h))
                require(direct==converted,"trace identity")
            signs=[sum(c*t**j for j,c in enumerate(h)) for t in nodes]
            require(all((-1)**(g-i)*y>0 for i,y in enumerate(signs)),"separating signs")
            values=[resultant(P,m) for m in range(1,6)]
            records.append(values)
            out.append(dict(g=g,q=q,branch='+' if eps==1 else '-',a0_to_ag=' '.join(map(str,a)),
                            trace_ascending=' '.join(map(str,h)),test_points=' '.join(map(str,nodes)),
                            signs=''.join('+' if x>0 else '-' for x in signs),
                            **{f'C{i+1}':v for i,v in enumerate(values)}))
        A,B=records
        require(A[:4]==B[:4] and A[4]!=B[4],"four equal counts, fifth different")
        if g==7:
            require(A==[77190,5741546580,491672650233240,38384320266833808960,3034210180651901097598950]
                    and B[4]==3053677395492984203829750,"published note values")
    return out


def check_interpolation():
    # Each coefficient of P has q-degree <= g. The determinant has size m
    # and every entry is a sum of coefficients. Hence deg_q difference <= mg.
    out=[]
    for g in (7,8):
        for m in range(1,5):
            for i in range(g*m+1):
                q=2*i+1
                vals=[resultant(case(g,q,e)[1],m) for e in (1,-1)]
                require(vals[0]==vals[1],("failed polynomial identity",g,m,q))
            out.append(dict(g=g,m=m,degree_upper=g*m,distinct_nodes=g*m+1))
    return out


def full_rank(rows):
    # Only full column rank is required. Small integer entries start at 0,1.
    A=[list(v) for v in rows]
    if not A or len(A)<len(A[0]):
        return False
    for j in range(len(A[0])):
        r=next((k for k in range(j,len(A)) if A[k][j]),None)
        if r is None:
            return False
        A[r],A[j]=A[j],A[r]
        for i in range(j+1,len(A)):
            if A[i][j]:
                row=[u*A[j][j]-v*A[i][j] for u,v in zip(A[i],A[j])]
                c=gcd(*row) or 1
                A[i]=[x//c for x in row]
    return True


def rank_windows(g,m):
    return all(full_rank([[int(j%i==0) for j in range(k,min(2*k,g)+1)] for i in range(1,m+1)])
               for k in range(1,g+1))


def matrix_test():
    out=[]
    for g in range(1,41):
        a,b=0,g
        while b-a>1:
            m=(a+b)//2
            if rank_windows(g,m):
                b=m
            else:
                a=m
        require((b==g)==(g&(g-1)==0),("powers of two",g,b))
        out.append(dict(g=g,first_indices_sufficient_by_rank=b))
    require([v['first_indices_sufficient_by_rank'] for v in out[:8]]==[1,2,2,4,4,4,5,8],"small ranks")
    return out


def constants():
    r=Q(1,9)
    t=Q(9,32)
    rho=(1-r)**4
    def B(g):
        h=(g+2)//2
        return (1+r*r)*Q(g,2)*t**h/(rho**g*(1-rho**g)*(1-t+t**h))
    entries=[]
    for g,b in zip([1,3,5,7],[61,82,89,86]):
        require(B(g)<Q(b,100),"uniform contraction")
        entries.append({"g":g,"B_exact":str(B(g)),"strict_upper":str(Q(b,100))})
    ratio=Q(9,7)*t*(1+t**4/(1-t))/rho**2
    require(ratio<Q(94,100),"induction ratio")
    return {'base':entries,'induction_ratio_upper':str(ratio)}


def run():
    return dict(constants=constants(),examples=check_concrete(),polynomial_identities=check_interpolation(),
                sufficient_windows=matrix_test())


if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
