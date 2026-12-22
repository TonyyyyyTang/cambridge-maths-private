import sympy as sp
x=sp.symbols('x',real=True); m,w,h=sp.symbols('m omega hbar',positive=True); I=sp.I
f=sp.Function('f')(x)
p=lambda g:-I*h*sp.diff(g,x)
A=lambda g:p(g)-I*m*w*x*g
B=lambda g:p(g)+I*m*w*x*g
H=lambda g:p(p(g))/(2*m)+m*w**2*x**2*g/2
z=lambda e:sp.simplify(sp.expand(e))==0
assert z(B(A(f))-2*m*(H(f)-h*w*f/2)) and z(A(B(f))-2*m*(H(f)+h*w*f/2))
assert z(H(A(f))-A(H(f))+h*w*A(f))
print("(a) and [H,A]=-hbar omega A: ok")
J=lambda e:sp.integrate(sp.expand(e),(x,-sp.oo,sp.oo))
g=sp.exp(-m*w*x**2/(2*h))
chi=(1+(2-I)*x+I*x**3)*g; psi=(I-x+3*x**2)*g
assert z(J(sp.expand(sp.conjugate(chi)*A(psi)))-J(sp.expand(sp.conjugate(B(chi))*psi)))
print("(c) sample integral identity: ok")
for n in range(5):
    phi=sp.expand(sp.hermite(n,sp.sqrt(m*w/h)*x))*g; E=(n+sp.Rational(1,2))*h*w
    assert z(H(phi)-E*phi)
    a=sp.expand(A(phi))
    if n==0: assert z(a)
    else: assert not z(a) and z(H(a)-(E-h*w)*a)
    assert z(J(sp.expand(a*sp.conjugate(a)))-2*m*(E-h*w/2)*J(phi**2))
    c=phi
    for _ in range(n): c=sp.expand(A(c))
    assert not z(c) and z(A(c))
print("(b),(d),(f) on n=0..4, A phi_0=0, ladder stops after n steps: ok")
print("PASS IB_2016_P2_q17B")
