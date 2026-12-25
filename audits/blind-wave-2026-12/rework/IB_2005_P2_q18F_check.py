"""Solve the normal equations in the monomial basis exactly and compare with the Chebyshev formula."""
import sympy as sp
x=sp.symbols('x')
def m(k): return 0 if k%2 else sp.pi*sp.binomial(k,k//2)/2**k        # int x^k/sqrt(1-x^2)
def b(k): return 0 if k%2 else sp.Rational(2,k+1)                      # int x^k * sqrt(1-x^2)/sqrt(1-x^2)
def claim(n): return 2/sp.pi-4/sp.pi*sum(sp.chebyshevt(2*j,x)/(4*j*j-1) for j in range(1,n//2+1))
for n in range(0,9):
    G=sp.Matrix(n+1,n+1,lambda i,j:m(i+j)); c=G.LUsolve(sp.Matrix([b(i) for i in range(n+1)]))
    assert sp.simplify(sp.expand(sum(c[i]*x**i for i in range(n+1))-claim(n)))==0,n
th=sp.symbols('t')
assert sp.integrate(1/sp.sqrt(1-x**2),(x,-1,1))==sp.pi and all(sp.integrate(sp.cos(th)**k,(th,0,sp.pi))==m(k) for k in range(7))
print("n=2:",sp.expand(claim(2))," n=4:",sp.expand(claim(4))); print("all checks passed for n=0..8")
