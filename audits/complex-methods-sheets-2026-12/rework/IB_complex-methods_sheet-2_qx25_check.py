"""Auditor's checks for IB/complex-methods/sheet-2/qx25."""
import sympy as sp, mpmath as mp
mp.mp.dps = 25
a, b, t, z = sp.symbols('a b theta z', positive=True)
s = sp.sqrt(a**2 - b**2); rho = (a - s)/b; c = (a + s)/2
assert sp.simplify(c*(1 + rho**2) - a) == 0 and sp.simplify(2*c*rho - b) == 0
assert sp.simplify(sp.expand(c*(1 + rho*z)*(1 + rho/z) - (a + b*(z + 1/z)/2))) == 0
print("factorisation a + b cos = c (1+rho z)(1+rho/z) ok")
r = sp.symbols('r', positive=True); C = sp.symbols('C', positive=True)
assert sp.residue((sp.log(C) + 2*sp.log(1 + r*z))/z, z, 0) == sp.log(C)
print("residue at 0 = log c")
for A, B in ((2, 1), (5, 4), (1.001, 1), (10, 0.01)):
    A, B = mp.mpf(A), mp.mpf(B)
    q = mp.quad(lambda x: mp.log(A + B*mp.cos(x)), mp.linspace(0, 2*mp.pi, 9))
    e = 2*mp.pi*mp.log((A + mp.sqrt(A*A - B*B))/2)
    print(mp.nstr(A, 5), mp.nstr(B, 5), mp.nstr(q, 15), mp.nstr(e, 15)); assert abs(q - e) < 1e-12
print("all ok")
