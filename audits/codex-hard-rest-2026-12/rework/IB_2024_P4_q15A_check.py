import sympy as sp, mpmath as mp
x,t=sp.symbols('x t',real=True); h=sp.Symbol('hbar',positive=True); phi=sp.Symbol('phi')
for s in (1,-1):
    xi=sp.Rational(s,2)/h; al=-s*sp.I
    B=xi*sp.tan(phi+al*t); A=sp.cos(phi+al*t)**sp.Rational(-1,2)
    assert sp.simplify(sp.diff(B,t)+sp.I/(2*h)+2*sp.I*h*B**2)==0
    assert sp.simplify(sp.diff(A,t)/A+sp.I*h*B)==0
    psi=A*sp.exp(-B*x**2)
    assert sp.simplify((sp.I*h*sp.diff(psi,t)+h**2/2*sp.diff(psi,x,2)+x**2*psi/2)/psi)==0
print('ODEs and Schrodinger equation verified for both sign choices')
H=mp.mpf('0.7'); ph=mp.mpc('0.6','0.35')
for tt in (0,0.5,1.7):
    B=mp.tan(ph-1j*tt)/(2*H); a=mp.cos(ph-1j*tt)**-0.5
    p=lambda X:a*mp.exp(-B*X*X); p2=lambda X:(4*B*B*X*X-2*B)*p(X)
    L=12/mp.sqrt(2*B.real); g=mp.linspace(-L,L,41)
    N=mp.quad(lambda X:abs(p(X))**2,g)
    x2=mp.quad(lambda X:X*X*abs(p(X))**2,g)/N
    P2=-H**2*mp.quad(lambda X:mp.conj(p(X))*p2(X),g)/N
    u=ph.real; v=ph.imag-tt
    assert abs(x2-1/(4*B.real))<1e-9*x2 and abs(P2-H**2*abs(B)**2/B.real)<1e-9*abs(P2)
    assert abs(x2-H*(mp.cosh(2*v)+mp.cos(2*u))/(2*mp.sin(2*u)))<1e-9*x2
    assert abs(P2-H*(mp.cosh(2*v)-mp.cos(2*u))/(2*mp.sin(2*u)))<1e-9*abs(P2)
    print(tt,'N',mp.nstr(N,12),'<x2>',mp.nstr(x2,10),'<p2>',mp.nstr(P2.real,10),'<p2>-<x2>',mp.nstr((P2-x2).real,10))
print('expected conserved',mp.nstr(-H*mp.cot(2*ph.real),10)); print('OK')
