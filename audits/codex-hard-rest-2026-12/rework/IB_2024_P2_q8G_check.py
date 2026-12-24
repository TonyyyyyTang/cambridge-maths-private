import sympy as sp, random, itertools
from math import factorial
random.seed(2)
# (a) product (T-t11)...(T-tnn)=0 for upper-triangular T, and dim span(I,A,..)<=n
for n in range(1,6):
    T=sp.Matrix(n,n,lambda i,j: random.choice([0,1,1,2,-3]) if i<=j else 0)
    P=sp.eye(n)
    for i in range(n): P=P*(T-T[i,i]*sp.eye(n))
    assert P==sp.zeros(n)
    S=sp.randMatrix(n,n,-3,3)
    while S.det()==0: S=sp.randMatrix(n,n,-3,3)
    A=S*T*S.inv(); rows=[list(A**k) for k in range(n+1)]
    assert sp.Matrix(rows).rank()<=n
# (b) eigenfunction built from arbitrary data on [0,|r|), exact arithmetic
F=sp.Rational
def eig(g,mu,r):
    def f(x):
        k=sp.floor(x/abs(r)); base=x-k*abs(r); k=k if r>0 else -k
        return mu**k*g(base)
    return f
g=lambda x: x**3-5*x+F(1,3)
for r in (F(3,2),F(-7,5)):
    for lam in (F(0),F(2),F(-3),F(-1,2)):
        f=eig(g,1+lam,r)
        for _ in range(60):
            x=F(random.randint(-200,200),random.randint(1,17)); assert f(x+r)-f(x)==lam*f(x)
x=sp.symbols('x')
D=lambda p,r: sp.expand(p.subs(x,x+r)-p)
for n in range(1,6):
    rs=sp.symbols('r1:%d'%(n+1)); a=sp.symbols('a0:%d'%(n+1)); p=sum(a[i]*x**i for i in range(n+1))
    for r in rs: p=D(p,r)
    assert sp.expand(p-factorial(n)*a[n]*sp.prod(rs))==0
print("triangular CH, dim span<=n, eigenfunctions, D_{r1}..D_{rn}p = n! a_n r1..rn: OK")
