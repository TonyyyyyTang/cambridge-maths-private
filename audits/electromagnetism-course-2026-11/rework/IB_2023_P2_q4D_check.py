"""Blind audit check, IB 2023 P2 4D."""
import sympy as sp
r, a, d, L, e = sp.symbols('r a d L epsilon0', positive=True)
lam = sp.symbols('lambda', real=True)
b = a + d
E = lam/(2*sp.pi*e*r)
assert sp.simplify(sp.diff(r*E, r)) == 0                       # div E = 0 in the gap
assert sp.simplify(e*E.subs(r,a)*2*sp.pi*a - lam) == 0         # sigma_a * 2 pi a = lambda
assert sp.simplify(-e*E.subs(r,b)*2*sp.pi*b + lam) == 0        # outer face carries -lambda
V = sp.integrate(E, (r, a, b)); lg = sp.log(b/a); Q = lam*L
eq = lambda p, q: sp.simplify(sp.expand_log(p-q, force=True)) == 0
assert eq(V, lam*lg/(2*sp.pi*e))
C = 2*sp.pi*e*L/lg
assert eq(C*V, Q)
U = sp.integrate(e/2*E**2*2*sp.pi*r*L, (r, a, b))
assert eq(U, lam**2*L*lg/(4*sp.pi*e)) and eq(U, Q*V/2)
assert sp.limit(C*d/(2*sp.pi*a*L*e), d, 0) == 1               # parallel plates e0 A/d
print("PASS: E, V, C, U and U=QV/2; thin-gap limit gives eps0 A/d")
