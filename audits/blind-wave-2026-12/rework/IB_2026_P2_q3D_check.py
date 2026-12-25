import sympy as sp, mpmath as mp
x=sp.symbols('x',real=True); n=sp.symbols('n',integer=True,positive=True)
a0=sp.integrate(x**2,(x,-1,1)); an=sp.simplify(sp.integrate(x**2*sp.cos(n*sp.pi*x),(x,-1,1)))
print("a0 =",a0,", an =",an); assert a0==sp.Rational(2,3) and sp.simplify(an-4*(-1)**n/(sp.pi**2*n**2))==0
S=sp.symbols('S'); val=sp.solve(sp.Eq(a0**2/2+16/sp.pi**4*S,sp.integrate(x**4,(x,-1,1))),S)[0]
print("S =",val, float(val), "direct sum", mp.nsum(lambda k:1/k**4,[1,mp.inf])); assert val==sp.pi**4/90
assert abs(mp.nsum(lambda k:1/k**4,[1,mp.inf])-mp.mpf(sp.N(val,20)))<1e-12
# Parseval on an independent function with cos, sin and constant parts: f = exp(x)
f=mp.exp; q=lambda g:mp.quad(g,mp.linspace(-1,1,9))
A0=q(f); sh=mp.sinh(1)
A=lambda k:2*(-1)**int(k)*sh/(1+(k*mp.pi)**2); B=lambda k:-k*mp.pi*A(k)
for k in (1,2,3): assert abs(q(lambda t:f(t)*mp.cos(k*mp.pi*t))-A(k))<1e-10 and abs(q(lambda t:f(t)*mp.sin(k*mp.pi*t))-B(k))<1e-10
R=A0**2/2+mp.nsum(lambda k:4*sh**2/(1+(k*mp.pi)**2),[1,mp.inf]); print("exp test:",R,q(lambda t:f(t)**2)); assert abs(R-q(lambda t:f(t)**2))<1e-8
# misprint in stated range of n,m: n=1, m=-1
print("int cos(pi x)cos(-pi x) =",sp.integrate(sp.cos(sp.pi*x)**2,(x,-1,1)),"although n != m")
