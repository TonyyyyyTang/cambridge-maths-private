"""Blind audit check, IB 2020 P2 5D."""
import sympy as sp
r, R, e = sp.symbols('r R epsilon0', positive=True)
Q1, Q2 = sp.symbols('Q1 Q2', real=True)
k = 1/(4*sp.pi*e)
E = [sp.Integer(0), k*Q1/r**2, k*(Q1+Q2)/r**2]
phi = [k*(Q1/R+Q2/(2*R)), k*(Q1/r+Q2/(2*R)), k*(Q1+Q2)/r]
for a, b in zip(E, phi):
    assert sp.simplify(a+sp.diff(b, r)) == 0
assert sp.simplify((phi[0]-phi[1]).subs(r, R)) == 0
assert sp.simplify((phi[1]-phi[2]).subs(r, 2*R)) == 0
assert sp.limit(phi[2], r, sp.oo) == 0
# jumps sigma/epsilon0
assert sp.simplify((E[1]-E[0]).subs(r, R) - Q1/(4*sp.pi*R**2)/e) == 0
assert sp.simplify((E[2]-E[1]).subs(r, 2*R) - Q2/(4*sp.pi*(2*R)**2)/e) == 0
U = sp.integrate(sp.expand(e/2*E[1]**2*4*sp.pi*r**2), (r,R,2*R)) + sp.integrate(sp.expand(e/2*E[2]**2*4*sp.pi*r**2), (r,2*R,sp.oo))
claim = (2*Q1**2+2*Q1*Q2+Q2**2)/(16*sp.pi*e*R)
assert sp.simplify(U-claim) == 0
assert sp.simplify((Q1*phi[0]+Q2*phi[2].subs(r, 2*R))/2-claim) == 0
print("PASS: E=-phi', continuity, surface jumps, field energy = (1/2) sum Q phi = (2Q1^2+2Q1Q2+Q2^2)/(16 pi eps0 R)")
