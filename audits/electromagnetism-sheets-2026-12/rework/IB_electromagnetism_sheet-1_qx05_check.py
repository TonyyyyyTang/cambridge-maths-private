"""Blind-audit checks for IB/electromagnetism/sheet-1/qx05."""
import sympy as sp
from scipy.integrate import quad
import math

z, s = sp.symbols('z s', positive=True)
k, r0, e0 = sp.symbols('k rho0 epsilon0', positive=True)
claim = r0/(e0*k)*(1 - sp.exp(-k*z))

# Pillbox -z..z, using E(-z) = -E(z): 2 E = Q/(A eps0)
Q = sp.integrate(r0*sp.exp(k*s), (s, -z, 0)) + sp.integrate(r0*sp.exp(-k*s), (s, 0, z))
assert sp.simplify(Q/(2*e0) - claim) == 0
print("pillbox flux gives the printed E(z): ok")

# Differential form, both half-spaces, and continuity at 0
w = sp.symbols('w', real=True)
Ep = claim.subs(z, w); Em = -claim.subs(z, -w)
assert sp.simplify(sp.diff(Ep, w) - r0*sp.exp(-k*w)/e0) == 0
assert sp.simplify(sp.diff(Em, w) - r0*sp.exp(k*w)/e0) == 0
assert Ep.subs(w, 0) == 0 and Em.subs(w, 0) == 0
print("div E = rho/eps0 for z>0 and z<0, E continuous at 0: ok")

# Symmetry: only (0,0,c) is fixed by every rotation about the z-axis
a, b, c, t = sp.symbols('a b c t', real=True)
R = sp.Matrix([[sp.cos(t), -sp.sin(t), 0], [sp.sin(t), sp.cos(t), 0], [0, 0, 1]])
v = sp.Matrix([a, b, c])
assert sp.solve(list((R.subs(t, sp.pi)*v - v)), [a, b], dict=True) == [{a: 0, b: 0}]
print("rotation by pi alone forces Ex = Ey = 0: ok")

# Independent route: superpose charged sheets, each giving sgn(z-s) rho ds/(2 eps0)
for kk in (0.7, 2.0):
    for zz in (0.3, 1.0, 4.0):
        f = lambda u: math.exp(-kk*abs(u))
        lo = quad(f, -math.inf, 0)[0] + quad(f, 0, zz)[0]
        hi = quad(f, zz, math.inf)[0]
        assert abs((lo - hi)/2 - (1 - math.exp(-kk*zz))/kk) < 1e-8
print("superposition of charged sheets agrees numerically: ok")
