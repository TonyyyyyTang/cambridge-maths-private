"""Blind-audit checks for IB/electromagnetism/sheet-1/qx07."""
import sympy as sp, math
from scipy.integrate import quad, dblquad

r, z, a, sg, e0, u = sp.symbols('r z a sigma epsilon0 u', positive=True)

Phi = sg/(2*e0)*(sp.sqrt(z**2 + a**2) - z)                 # z > 0
F = sp.sqrt(r**2 + z**2)                                   # antiderivative of r/sqrt(r^2+z^2)
assert sp.simplify(sp.diff(F, r) - r/sp.sqrt(r**2 + z**2)) == 0
assert sp.simplify(sg/(2*e0)*(F.subs(r, a) - F.subs(r, 0)) - Phi) == 0
print("potential: ok")

Ez = sg/(2*e0)*(1 - z/sp.sqrt(z**2 + a**2))
assert sp.simplify(-sp.diff(Phi, z) - Ez) == 0
print("field = -dPhi/dz: ok")

jump = sp.limit(Ez, z, 0, '+') - (-sp.limit(Ez, z, 0, '+'))   # E_z odd in z
assert sp.simplify(jump - sg/e0) == 0
print("discontinuity sigma/eps0: ok")

Q = sp.pi*a**2*sg
ratio = sp.simplify(Ez/(Q/(4*sp.pi*e0*z**2)))
ser = sp.series(ratio.subs(z, 1/u), u, 0, 4).removeO()
assert sp.simplify(ser - (1 - sp.Rational(3, 4)*a**2*u**2)) == 0
print("far field: E/(Q/4 pi eps0 z^2) = 1 - 3a^2/(4z^2) + ...: ok")

# Numerics with sigma = eps0 = 1, both signs of z, from Coulomb's law directly
A = 1.3
for zz in (-2.0, -0.4, 0.4, 2.0, 5.0):
    P = quad(lambda q: q/(2*math.sqrt(q*q + zz*zz)), 0, A)[0]
    assert abs(P - 0.5*(math.hypot(zz, A) - abs(zz))) < 1e-9
    E = quad(lambda q: q*zz/(2*(q*q + zz*zz)**1.5), 0, A)[0]
    assert abs(E - 0.5*(math.copysign(1, zz) - zz/math.hypot(zz, A))) < 1e-9
    Ex = dblquad(lambda q, t: -q*q*math.cos(t)/(4*math.pi*(q*q + zz*zz)**1.5),
                 0, 2*math.pi, 0, A)[0]
    assert abs(Ex) < 1e-8
print("direct Coulomb integration, both sides of the disc, transverse field 0: ok")
