"""Exact forward-difference certificates. All polynomials have degree at most 3."""
from itertools import product


def determinant(matrix):
    (a,b,c), (d,e,f), (g,h,i) = matrix
    return (e*i-f*h)*a + (f*g-i*d)*b + (d*h-e*g)*c


def family(delta):
    """Return the balanced matrix at prescribed distance delta."""
    h = delta//2
    a = delta-h
    c = [(delta+i)//3 for i in range(3)]
    b = [h-z for z in c]
    return ((a,b[0],-c[0]), (-c[1],a,b[1]), (b[2],-c[2],a))


def cofactors(M):
    for i,j in product(range(3),repeat=2):
        p,q = (x for x in range(3) if x!=i)
        a,b = (x for x in range(3) if x!=j)
        yield (-1)**(i+j)*(M[p][a]*M[q][b]-M[q][a]*M[p][b])


def polyvalue(d):
    t,j = divmod(d,6)
    A,B,C = ((0,0,0),(25,8,1),(38,14,2),(63,36,7),
             (76,52,12),(101,92,29))[j]
    return 38*t**3+A*t*t+B*t+C


def forward(vals):
    while vals:
        yield vals[0]
        vals = [b-a for a,b in zip(vals,vals[1:])]


def coeff_min(fun, start):
    data = [list(fun(start+6*i)) for i in range(4)]
    polys = list(zip(*data))
    arrays = [list(forward(col)) for col in polys]
    return [min(col) for col in zip(*arrays)]


def inverse_tests(d):
    M = family(d)
    D = determinant(M)
    if D != polyvalue(d):
        raise AssertionError(('determinant formula',d,M,D))
    return [2*D+eps*d*z for z in cofactors(M) for eps in (1,-1)]


def margins(r,o,D):
    g=r*(r+1)*(2*r+1)//6
    B=4*g+2*r+1
    P=2*r*r+2*r+1
    V=B+o*P
    pprev=2*r*r-2*r+1
    I=B-(4*r*r+2)
    L=8*r-4+o*(2*r+1)
    J=4+o
    G=D-V
    M=B-24*r+28
    return {
     'A0':7*I-D, 'A1a':7*(B-8*r+4)-2*D, 'A1b':7*(B-4*r)-3*D, 'A1c':7*(2*r**3+r)//3-D,
     'A2a':7*(B-2+o*pprev)-5*D,'A2b':7*g-D, 'A3a':7*(V+2*g)-9*D,
     'B1':2*D-7*(L-J),'B2':2*D-7*J-14*G,
     'B3':M-2*G,'B4':7*(M+12*r-20-2*G)-D,
     'B5':I-8*r+12-G,'B6':7*(I-G)-D}


def tests(d):
    r,o = divmod(d-1,2)
    D = {7:70,8:92}.get(d,polyvalue(d))
    return list(margins(r,o,D).values())


def hexagon():
    A,B,C=(1,0),(0,1),(1,-1)
    groups = [{(0,0)}]+[{p,(-p[0],-p[1])} for p in (A,B,C)]
    L = set.union(*groups)

    def add(U,V):
        return {(a+c,b+d) for a,b in U for c,d in V}

    for r in (2,3,4):
        values = [[] for _ in range(7)]
        for selection in product((0,1),repeat=4):
            if not any(selection):
                continue
            Y = set.union(*(g for g,v in zip(groups,selection) if v))
            D = add(Y, {(0,0),A})
            for _ in range(r-1):
                D = add(D,L)
            values[len(Y)-1].append(len(D))
        row = [min(v) for v in values]
        print('hexagon, r =',r,'minima for m = 1,...,7',row)
        if any(5*t-2*(r+1)**2*m < 12 for m,t in enumerate(row[:6],1)):
            raise AssertionError(('proper layer',r,row))


def cyclic_examples():
    for k,N,a,b in ((4,27,4,10),(5,38,7,11),(6,70,16,25),(7,92,9,39)):
        for x,y,z in product(range(-k,k+1),repeat=3):
            if 0 < abs(x)+abs(y)+abs(z) <= k and (x+a*y+b*z)%N == 0:
                raise AssertionError((k,N,x,y,z))
        print('short relation test passed',k,N,(1,a,b))


def main():
    print('Minimum forward differences by degree, steps of six')
    for start in range(6,12):
        a = coeff_min(inverse_tests,start)
        if min(a)<0:
            raise AssertionError(('cofactors',start,a))
        print('cofactor test',start,a)
    for d in (7,8):
        a = tests(d)
        if min(a[:6]+a[7:])<=0 or (d==7 and a[6]<=0):
            raise AssertionError(('low order',d,a))
        print('direct inequalities',d,a)
    for start in range(9,15):
        a = coeff_min(tests,start)
        if min(a)<0 or a[0]==0:
            raise AssertionError(('inequalities',start,a))
        print('size inequalities',start,a)
    hexagon()
    cyclic_examples()


if __name__ == '__main__':
    main()
