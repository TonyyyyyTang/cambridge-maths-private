"""Blind audit check: expanding loop. Motional emf, current sign, induced field, force."""
import numpy as np, sympy as sp
t, B, R = sp.symbols('t B R', positive=True)
ph = sp.Symbol('phi', real=True)
r = sp.Function('r', positive=True)(t)
I = -sp.diff(B * sp.pi * r**2, t) / R
assert sp.simplify(I + 2 * sp.pi * B * r * sp.diff(r, t) / R) == 0
# independently: motional emf = closed integral of (v x B).dl, anticlockwise about +z
rh = sp.Matrix([sp.cos(ph), sp.sin(ph), 0]); th = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0]); zh = sp.Matrix([0, 0, 1])
emf = sp.integrate(sp.simplify((sp.diff(r, t) * rh).cross(B * zh).dot(th) * r), (ph, 0, 2 * sp.pi))
assert sp.simplify(emf - I * R) == 0
f = (I * th).cross(B * zh)
assert sp.simplify(f + 2 * sp.pi * B**2 * r * sp.diff(r, t) / R * rh) == sp.zeros(3, 1)
# energy: power against the Lorentz force equals Ohmic heating
assert sp.simplify(-f.dot(sp.diff(r, t) * rh) * 2 * sp.pi * r - I**2 * R) == 0
# Biot-Savart (mu0/4pi = 1, unit radius) for I = +1: in-plane field
a = np.linspace(0, 2 * np.pi, 20001)[:-1]; da = a[1] - a[0]
P = np.c_[np.cos(a), np.sin(a), 0 * a]; dl = np.c_[-np.sin(a), np.cos(a), 0 * a] * da
def Bz(s, q=0.7):
    D = np.array([s * np.cos(q), s * np.sin(q), 0]) - P
    return (np.cross(dl, D) / np.linalg.norm(D, axis=1)[:, None]**3).sum(0)
assert abs(Bz(0)[2] - 2 * np.pi) < 1e-6
for s in np.linspace(0, 0.98, 50): assert Bz(s)[2] > 0
for s in np.linspace(1.02, 6, 50): assert Bz(s)[2] < 0
for rdot in (0.3, -0.3):
    i = -2 * np.pi * rdot
    assert np.sign(i * Bz(0.4)[2]) == -np.sign(rdot)      # field inside: reduced iff expanding
    assert np.sign(i) == -np.sign(rdot)                    # radial force opposes the motion
print("PASS IB/2024/P4/q5C: I = -2 pi B r r'/R, field and force signs, energy balance")
