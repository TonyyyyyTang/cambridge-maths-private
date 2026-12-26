import sympy as sp
x,l=sp.symbols('x lambda'); a=sp.symbols('a0:4')
def ser(lam,K):
    c=[sp.Integer(1)]
    for k in range(K): c.append(sp.factor(c[-1]*(k-lam)/(k+1)**2))
    return c
c=ser(l,8); y=sum(c[k]*x**k for k in range(9))
res=sp.Poly(sp.expand(x*sp.diff(y,x,2)+(1-x)*sp.diff(y,x)+l*y),x)
assert all(sp.expand(res.coeff_monomial(x**k))==0 for k in range(8))
Y=[sum(ck*x**k for k,ck in enumerate(ser(sp.Integer(n),n))) for n in range(7)]
I=lambda f: sp.integrate(sp.expand(sp.exp(-x)*sp.expand(f)),(x,0,sp.oo))
for n in range(7):
    assert sp.degree(Y[n],x)==n and sp.expand(x*sp.diff(Y[n],x,2)+(1-x)*sp.diff(Y[n],x)+n*Y[n])==0
    for m in range(n+1): assert I(Y[m]*Y[n])==(1 if m==n else 0)
for n in range(1,6):
    S=[sp.expand(Y[m]) for m in range(n)]+[sp.expand(Y[m]*Y[n]) for m in range(n)]
    assert sp.Matrix(2*n,2*n,lambda i,j:S[i].coeff(x,j)).det()!=0
r1,r2=sp.solve(Y[2],x); f=sum(a[k]*x**k for k in range(4)); y1=lambda t:Y[1].subs(x,t)
w1=y1(r2)/(y1(r2)-y1(r1)); w2=-y1(r1)/(y1(r2)-y1(r1))
assert sp.simplify(sp.expand(I(f)-w1*f.subs(x,r1)-w2*f.subs(x,r2)))==0
assert sp.simplify(I(x**4)-w1*r1**4-w2*r2**4)!=0
print("all checks passed; zeros",r1,r2,"weights",sp.simplify(w1),sp.simplify(w2))
