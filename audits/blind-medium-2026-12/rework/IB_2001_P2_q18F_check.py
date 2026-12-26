from sympy import *
x=symbols('x1:4',real=True); hb=symbols('hbar',positive=True); a,lam=symbols('a lambda')
p=lambda i,f:-I*hb*diff(f,x[i])
L=[lambda f,i=i:x[(i+1)%3]*p((i+2)%3,f)-x[(i+2)%3]*p((i+1)%3,f) for i in range(3)]
F=Function('F')(*x)
for i in range(3):
    j,k=(i+1)%3,(i+2)%3
    assert expand((L[i](L[j](F))-L[j](L[i](F))-I*hb*L[k](F)).doit())==0
L2=lambda f:sum(L[i](L[i](f)) for i in range(3))
for s in (1,-1):
    M=lambda f:L[0](f)+s*I*L[1](f)
    assert expand((L[2](M(F))-M(L[2](F))-s*hb*M(F)).doit())==0
    assert expand((L2(M(F))-M(L2(F))).doit())==0
r=sqrt(sum(t*t for t in x)); f=Function('f')
psi=(x[2]**2+a*r**2)*f(r)
assert simplify(L[2](psi).doit())==0
R=simplify(((L2(psi).doit()-lam*psi)/f(r)).doit())
print("(L^2-lambda)psi/f =",factor(R))
sol=solve(Poly(expand(R),*x).coeffs(),[a,lam],dict=True); print(sol)
assert sol==[{a:-Rational(1,3),lam:6*hb**2}]
print("PASS")
