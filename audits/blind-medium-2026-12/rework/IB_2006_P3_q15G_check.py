import sympy as sp, numpy as np
x=sp.symbols('x'); n,m=sp.symbols('n m',integer=True,positive=True)
b=sp.simplify(2*sp.integrate(x*sp.sin(n*sp.pi*x),(x,0,1))); print("b_n =",b); assert sp.simplify(b-2*(-1)**(n+1)/(n*sp.pi))==0
yn=sp.exp(-x/2)*sp.sin(n*sp.pi*x)
assert sp.simplify(yn.diff(x,2)+yn.diff(x)+(n**2*sp.pi**2+sp.Rational(1,4))*yn)==0; print("eigenfunctions ok")
for i in range(1,4):
    for j in range(1,4):
        assert sp.simplify(sp.integrate(sp.exp(x)*yn.subs(n,i)*yn.subs(n,j),(x,0,1))-(sp.Rational(1,2) if i==j else 0))==0
print("orthogonality ok")
Y=sp.exp(-x/2)*(4*sp.sinh(x/2)/sp.sinh(sp.Rational(1,2))-4*x)
assert sp.simplify((Y.diff(x,2)+Y.diff(x)-x*sp.exp(-x/2)).rewrite(sp.exp))==0 and Y.subs(x,0)==0 and sp.simplify(Y.subs(x,1))==0
X=np.linspace(0,1,41); N=np.arange(1,4001)
S=np.exp(-X/2)*(np.sin(np.pi*np.outer(X,N))@(8*(-1.)**N/(N*np.pi*(4*N**2*np.pi**2+1))))
e=np.max(abs(S-sp.lambdify(x,Y,'numpy')(X))); print("series vs closed form",e); assert e<1e-8
print("PASS")
