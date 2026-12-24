import sympy as sp, mpmath as mp
X,a,h,m=sp.symbols('x a hbar m',positive=True); u=sp.symbols('u')
psi=lambda n:sp.sin(n*sp.pi*(X+a)/(2*a))/sp.sqrt(a)
E=lambda n:n**2*sp.pi**2*h**2/(8*m*a**2)
for n in range(1,6):
    assert sp.simplify(-h**2/(2*m)*sp.diff(psi(n),X,2)-E(n)*psi(n))==0
    assert psi(n).subs(X,-a)==0 and psi(n).subs(X,a)==0
    for k in range(1,6):
        assert sp.integrate(sp.expand((psi(n)*psi(k)).subs(a,1).subs(X,u-1)),(u,0,2))==(1 if n==k else 0)  # x+a=u, a=1 by scaling
f=sp.sqrt(2/a)*sp.sin(2*sp.pi*X/a)
assert sp.simplify(sp.integrate(f**2,(X,0,a)))==1
Eav=sp.simplify(sp.integrate(-h**2/(2*m)*f*sp.diff(f,X,2),(X,0,a))); print("E_av =",Eav)
assert sp.simplify(Eav-h**2/(2*m)*sp.integrate(sp.diff(f,X)**2,(X,0,a)))==0
for n in range(1,10):
    c=sp.simplify(sp.integrate((f*psi(n)).subs(a,1),(X,0,1)))
    t=1/sp.sqrt(2) if n==4 else 8*sp.sqrt(2)*sp.sin(n*sp.pi/2)/(sp.pi*(16-n**2))
    assert sp.simplify(c-t)==0
print("coefficients ok n=1..9")
S=mp.nsum(lambda n:(2*n+1)**2/((2*n+1)**2-16)**2,[0,mp.inf]); print("pi^2/S =",mp.pi**2/S)
assert abs(mp.pi**2/S-16)<1e-9
S0=mp.nsum(lambda n:1/((2*n+1)**2-16)**2,[0,mp.inf]); print("sum |a_n|^2 =",mp.mpf(1)/2+128/mp.pi**2*S0)
