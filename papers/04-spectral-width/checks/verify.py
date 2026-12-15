"""Exact symbolic checks for the endpoint constructions. Run with Python 3.10+ and SymPy."""

import sympy as s
m,t = s.symbols("m t")
w = s.Matrix([1,1,1,1,0,0,1])
Q = s.Matrix([
  [0,0,1,3, 0, 0, m/2], [0,0,3,3, 0, 0, m/2],
  [1,3,0,4, 0, 0, m/2], [3,3,4,0, 0, 0, m/2],
  [0,0,0,0, 1,-1,-m/2], [0,0,0,0,-1,-1,-m/2],
  [2,2,2,2,-4,-4, t]])
def krylov(A,z):
    cols = [z]
    for i in range(A.rows-1):
        cols.append(A*cols[-1])
    return s.Matrix.hstack(*cols)
def det(A,z):
    return s.factor(krylov(A,z).det(method="domain-ge"))
p = -18432*m**2*(3*m**2-8*m-8)*(31*m**2-40*m-8)
q = 6144*(4*t**2+4*t-39)*(4*t**2+20*t+17)
assert s.expand(det(Q.subs(t,0),w)-p)==0
assert s.expand(det(Q.subs(m,1),w)-q)==0
assert det(Q.subs(m,1),s.eye(7)[:,6])==-387072


from itertools import product
B = list(product((0,1),repeat=3))
def graph(sign):
    A = s.zeros(17)
    for x,(i,j,e) in enumerate(B):
        A[x,16] = A[16,x] = e
        A[x+8,16] = A[16,x+8] = e
        for y,(a,b,f) in enumerate(B,8):
            A[x+8,y] = int(i!=a)
            h,v = (-1)**(i*a+j+b), (-1)**(j*b+i+a+e+f)
            q,r = (-1)**(i*a+i+a), (-1)**(j*b+j+b+e+f)
            z = 2-q+r+sign*(h+v)
            assert z in (0,4)
            A[x,y] = A[y,x] = z//4
    return A
A,D = graph(1),graph(-1)
W = krylov(A,s.ones(17,1))
assert A*A==D*D and W==krylov(D,s.ones(17,1))
assert W.rank()==7 and len(set(map(tuple,W[:,:3].tolist())))==17
assert (A*A-2*s.eye(17)).rank()==7
def card(X,u):
    C = X.minor_submatrix(u,u)
    K = s.ones(16)-s.eye(16)-C
    return C.charpoly().all_coeffs(), K.charpoly().all_coeffs()
assert all(card(A,u)==card(D,u) for u in range(17))
def sevens(X):
    return list(X[1:,1:]*s.ones(16,1)).count(7)
assert sevens(A)-sevens(D)==1

print('Symbolic 7 by 7 determinants:',s.factor(p),s.factor(q),-387072)
print('All 17 pairs of card polynomials agree.')
print('Walk rank:',W.rank(), 'distinct rows:',len(set(map(tuple,W.tolist()))))
print('Degree-seven vertices on the distinguished cards:', sevens(A),sevens(D))
C=s.zeros(6)
for i,j in [(0,2),(1,2),(1,3),(1,4),(2,4),(3,5)]:
    C[i,j]=C[j,i]=1
o=s.ones(6,1)
assert (krylov(C,o).det(),C.det(),(C+s.eye(6)).det(),(o.T*(C+s.eye(6)).inv()*o)[0])==(8,-1,1,2)
for a in (-1,0,1):
    K=s.Matrix([[0,1,1,-1,-1],[1,0,-1,a,-a],[1,-1,0,-a,a],
                [-1,a,-a,0,1],[-1,-a,a,1,0]])
    assert K.rank()==4 and K*s.ones(5,1)==s.zeros(5,1)
print("Six-vertex seed and three five-vertex restrictions verified.")
