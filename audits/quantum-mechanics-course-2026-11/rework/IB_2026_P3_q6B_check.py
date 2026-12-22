"""Angular momentum commutators checked on an arbitrary function in the position representation."""
import sympy as sp
x = sp.symbols('x1:4', real=True); h = sp.symbols('hbar', positive=True)
f = sp.Function('f')(*x); R = range(3); e = sp.LeviCivita
X = lambda a: (lambda g: x[a]*g)
P = lambda a: (lambda g: -sp.I*h*sp.diff(g, x[a]))
L = lambda a: (lambda g: sum(e(a, b, c)*X(b)(P(c)(g)) for b in R for c in R))
com = lambda A, B: sp.expand(A(B(f)) - B(A(f)))
z = lambda u: sp.simplify(sp.expand(u)) == 0
n = 0
for a in R:
    for b in R:
        assert z(com(X(a), P(b)) - sp.I*h*(1 if a == b else 0)*f)
        assert z(com(X(a), X(b))) and z(com(P(a), P(b)))
        assert z(com(L(a), L(b)) - sp.I*h*sum(e(a, b, c)*L(c)(f) for c in R))
        assert z(com(L(a), X(b)) - sp.I*h*sum(e(a, b, c)*x[c]*f for c in R))
        assert z(com(L(a), P(b)) - sp.I*h*sum(e(a, b, c)*P(c)(f) for c in R))
        n += 1
# explicit case, sign included: [L_1,p_2] = +i hbar p_3 = hbar^2 d/dx_3, not zero
assert z(com(L(0), P(1)) - h**2*sp.diff(f, x[2])) and not z(com(L(0), P(1)))
print(f"PASS all commutators for {n} index pairs; [L1,p2] = i hbar p3 != 0")
