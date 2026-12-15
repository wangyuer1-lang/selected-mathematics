"""Check the resultant table by exact integer matrix arithmetic."""
import sympy as sp
x=sp.Symbol('x')
y=x+1/x
for h,expect in [(y**3+4,[12,48,108,768,12]),(y**3+2*y**2-4,[12,48,108,768,972])]:
    f=sp.expand(x**3*h)
    result=[sp.resultant(f,x**j-1,x) for j in range(1,6)]
    assert result==expect
    print(f, result)
