import sympy as sp
X=x1,x2,x3=sp.symbols('x1:4',real=True); h=sp.symbols('hbar',positive=True); I=sp.I
def L(i,g):
    j,k=(i+1)%3,(i+2)%3
    return -I*h*(X[j]*sp.diff(g,X[k])-X[k]*sp.diff(g,X[j]))
L2=lambda g:sum(L(i,L(i,g)) for i in range(3))
Lp=lambda g:L(0,g)+I*L(1,g)
Lm=lambda g:L(0,g)-I*L(1,g)
z=lambda e:sp.simplify(sp.expand(e))==0
g=sp.Function('g')(*X)
for i in range(3):
    j,k=(i+1)%3,(i+2)%3
    assert z(L(i,L(j,g))-L(j,L(i,g))-I*h*L(k,g))
    assert z(L(i,L2(g))-L2(L(i,g)))
assert z(L2(g)-Lm(Lp(g))-L(2,L(2,g))-h*L(2,g))
r=sp.sqrt(x1**2+x2**2+x3**2); f=sp.Function('f')(r); w=x1+I*x2
assert all(z(L(i,f).doit()) for i in range(3))
# concrete radial function with exact arithmetic, n negative included
for F in (sp.exp(-r),1/(1+r**2)):
  for n in range(-3,5):
    p=w**n*F
    assert z(L(2,p)-n*h*p) and z(Lp(p)) and z(L2(p)-n*(n+1)*h**2*p)
    q=Lm(p); assert z(q+2*n*h*x3*w**(n-1)*F)
    if n in(-2,0,1,2): assert z(L2(q)-n*(n+1)*h**2*q)
print("commutators, L^2 identity, eigenvalues n(n+1)hbar^2, L_- psi = -2 n hbar x3 w^(n-1) f: ALL OK")
