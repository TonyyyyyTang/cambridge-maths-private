import sympy as sp
x=sp.symbols('x',real=True); a=sp.symbols('a',positive=True); I=lambda f:sp.simplify(sp.integrate(sp.expand_trig(sp.expand(f)) if 0 else f,(x,-a,a)))
def phi(n): return (sp.cos if n%2 else sp.sin)(n*sp.pi*x/(2*a))/sp.sqrt(a)
for n in range(1,6):
    assert sp.simplify(phi(n).subs(x,a))==0==sp.simplify(phi(n).subs(x,-a))
    assert sp.simplify(-phi(n).diff(x,2)-(n*sp.pi/(2*a))**2*phi(n))==0
    for m in range(1,6): assert I(phi(n)*phi(m))==(1 if n==m else 0)
psi=(sp.cos(sp.pi*x/(2*a))+2*sp.sin(sp.pi*x/a))/sp.sqrt(5*a)
assert I(psi**2)==1
print('P_n',[sp.simplify(I(phi(n)*psi)**2) for n in range(1,5)])
g=sp.cos(sp.pi*x/(4*a))/sp.sqrt(2*a)
P=sp.simplify(I(g*phi(1))**2); print('symmetric doubling',P,sp.N(P)); assert sp.simplify(P-sp.Rational(64,9)/sp.pi**2)==0
h=sp.sin(sp.pi*(x+a)/(4*a))/sp.sqrt(2*a)
P=sp.simplify(I(h*phi(1))**2); print('one wall moved',P,sp.N(P)); assert sp.simplify(P-sp.Rational(32,9)/sp.pi**2)==0
print('ALL OK')
