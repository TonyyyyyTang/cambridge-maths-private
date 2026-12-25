import sympy as sp
x = sp.symbols('x', real=True); m, w, hb = sp.symbols('m omega hbar', positive=True)
b = sp.sqrt(m*w/hb); I = sp.I
p = lambda f: -I*hb*sp.diff(f, x)
a = lambda f: (b*x*f + I/(b*hb)*p(f))/sp.sqrt(2)
ad = lambda f: (b*x*f - I/(b*hb)*p(f))/sp.sqrt(2)
H = lambda f: -hb**2/(2*m)*sp.diff(f, x, 2) + m*w**2*x**2*f/2
F = sp.Function('F')(x); z = lambda e: sp.simplify(sp.expand(e)) == 0
assert z(a(ad(F)) - ad(a(F)) - F)
assert z(x*F - (a(F)+ad(F))/(sp.sqrt(2)*b))
assert z(p(F) - I*b*hb*(ad(F)-a(F))/sp.sqrt(2))
assert z(H(F) - hb*w*(ad(a(F)) + F/2))
assert z(H(ad(F)) - ad(H(F)) - hb*w*ad(F))
psi = (b**2/sp.pi)**sp.Rational(1, 4)*sp.exp(-b**2*x**2/2)
assert z(a(psi))
f = psi
for n in range(5):
    assert z(H(f) - (n+sp.Rational(1, 2))*hb*w*f)
    N = sp.simplify(sp.integrate(sp.expand(f**2), (x, -sp.oo, sp.oo)))
    assert N == sp.factorial(n); print("n =", n, "E/(hbar omega) =", n+sp.Rational(1, 2), " norm^2 =", N)
    f = sp.expand(ad(f))
# bound for a trial state, hbar=m=omega=1: <H> - 1/2 = |a phi|^2
s = {m: 1, w: 1, hb: 1}; phi = (1+x+I*x**2)*sp.exp(-x**2)
J = lambda e: sp.simplify(sp.integrate(sp.expand(e), (x, -sp.oo, sp.oo)))
n2 = J(sp.conjugate(phi)*phi); eH = J(sp.conjugate(phi)*H(phi).subs(s)); ap = a(phi).subs(s)
assert sp.simplify(eH - n2/2 - J(sp.expand(sp.conjugate(ap)*ap))) == 0
print("trial state <H> =", sp.N(eH/n2, 6), ">= 0.5"); print("PASS")
