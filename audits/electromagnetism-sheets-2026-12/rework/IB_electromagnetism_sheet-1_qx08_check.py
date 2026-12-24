"""Blind audit check, sheet 1 Q8: spherical capacitor."""
import sympy as sp
r, b, c, Q, e = sp.symbols('r b c Q epsilon_0', positive=True)
E = Q/(4*sp.pi*e*r**2)
assert sp.simplify(sp.diff(r**2*E, r)) == 0                      # div E = 0 in the gap
assert sp.simplify(e*E.subs(r, b)*4*sp.pi*b**2 - Q) == 0         # total charge on r=b is +Q
assert sp.simplify(-e*E.subs(r, c)*4*sp.pi*c**2 + Q) == 0        # total charge on r=c is -Q
F = sp.integrate(E, r)
V = sp.simplify(F.subs(r, c) - F.subs(r, b))
C = sp.simplify(Q/V)
assert sp.simplify(C - 4*sp.pi*e*b*c/(c-b)) == 0
print('C =', C)
# independent route: field energy W = Q^2/(2C)
G = sp.integrate(sp.expand(e/2*E**2*4*sp.pi*r**2), r)
W = G.subs(r, c) - G.subs(r, b)
assert sp.simplify(W - Q**2/(2*C)) == 0
print('energy route agrees')
# thin gap -> parallel plates; c -> oo -> isolated sphere
h = sp.symbols('h', positive=True)
assert sp.limit(C.subs(c, b+h)*h, h, 0) == 4*sp.pi*e*b**2
assert sp.limit(C, c, sp.oo) == 4*sp.pi*e*b
print('limits agree')
