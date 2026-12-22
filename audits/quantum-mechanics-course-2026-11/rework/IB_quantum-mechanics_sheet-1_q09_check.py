"""Harmonic oscillator: the three solutions satisfy the TDSE and initial data; first recurrence of the state."""
import numpy as np, sympy as sp
x, t = sp.symbols('x t', real=True); h, m, K = sp.symbols('hbar m K', positive=True)
C0, C1 = sp.symbols('C0 C1'); w = sp.sqrt(K/m); al = h/sp.sqrt(m*K)
c0, c1 = C0*sp.exp(-x**2/(2*al)), C1*x*sp.exp(-x**2/(2*al))
s1, s2 = c0*sp.exp(-sp.I*w*t/2), c1*sp.exp(-3*sp.I*w*t/2)
s3 = (sp.sqrt(3)*s1 - sp.I*s2)/2
for s, init in ((s1, c0), (s2, c1), (s3, (sp.sqrt(3)*c0 - sp.I*c1)/2)):
    res = sp.I*h*sp.diff(s, t) + h**2/(2*m)*sp.diff(s, x, 2) - K*x**2*s/2
    assert sp.simplify(res) == 0 and sp.simplify(s.subs(t, 0) - init) == 0
T = 2*sp.pi*sp.sqrt(m/K)
assert sp.simplify(s3.subs(t, T) + s3.subs(t, 0)) == 0          # psi(T) = -psi(0)
# overlap |<psi(0)|psi(t)>| = |3/4 + e^{-i w t}/4| (normalised chi): equals 1 first at w t = 2 pi
th = np.linspace(0, 2*np.pi, 100001); ov = abs(.75 + .25*np.exp(-1j*th))
assert ov[1:-1].max() < 1 - 1e-10 and abs(ov[-1] - 1) < 1e-14
print("PASS TDSE and initial data for (i)-(iii); first equivalent time T = 2 pi sqrt(m/K), psi(T) = -psi(0)")
