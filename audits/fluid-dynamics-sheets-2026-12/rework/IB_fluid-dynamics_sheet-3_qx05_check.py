"""Blind-audit checks: U-tube oscillations (Bernoulli, energy, ODE integration)."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

t, z = sp.symbols('t z')
h, g, A1, A2, F = sp.symbols('h g A1 A2 F', positive=True)
Z = sp.Function('zeta')(t)
s = A2/A1
r = 1 - s
target = (h + r*Z)*Z.diff(t, 2) + r/2*Z.diff(t)**2 + g*Z

# Bernoulli at each surface, potentials vanishing at the base
def bern(phi, top):
    return (phi.diff(t) + phi.diff(z)**2/2 + g*z).subs(z, top)
z2, z1 = h + Z, h - s*Z
phi2, phi1 = Z.diff(t)*z, -s*Z.diff(t)*z
assert sp.simplify(phi2.diff(z) - z2.diff(t)) == 0      # kinematic condition, tube 2
assert sp.simplify(phi1.diff(z) - z1.diff(t)) == 0      # kinematic condition, tube 1
assert sp.simplify(A1*(z1 - h) + A2*(z2 - h)) == 0      # volume
diff = bern(phi2, z2) - bern(phi1, z1)
assert sp.simplify(diff - (1 + s)*target) == 0
print("Bernoulli difference = (1+A2/A1) * target: ok")

# independent: energy per unit density
E = (A2*z2*z2.diff(t)**2 + A1*z1*z1.diff(t)**2)/2 + g*(A2*z2**2 + A1*z1**2)/2
assert sp.simplify(E.diff(t) - A2*(1 + s)*Z.diff(t)*target) == 0
print("dE/dt = A2(1+A2/A1) zeta' * target: ok")

# numerical: energy conserved along solutions; small-amplitude period 2 pi sqrt(h/g)
def run(a1, a2, amp, H=1.0, G=9.81):
    q = a2/a1; R = 1 - q
    f = lambda T, y: [y[1], -(R/2*y[1]**2 + G*y[0])/(H + R*y[0])]
    ev = lambda T, y: y[1]
    ev.direction = 1
    sol = solve_ivp(f, (0, 12), [amp, 0], rtol=1e-11, atol=1e-13, events=ev, max_step=.02)
    en = a2*(1+q)*((H + R*sol.y[0])*sol.y[1]**2 + G*sol.y[0]**2)/2
    T0 = [e for e in sol.t_events[0] if e > 1e-6]
    return np.ptp(en)/en[0], T0[1] - T0[0], sol.y[0].min(), sol.y[0].max()
for a1, a2, amp in [(3, 1, .001), (3, 1, .5), (1, 3, .2), (1, 1, .5)]:
    d, T, lo, hi = run(a1, a2, amp)
    print(f"A1={a1} A2={a2} amp={amp}: energy drift {d:.1e}, period {T:.5f}, range [{lo:.4f},{hi:.4f}]")
    assert d < 1e-8
T = run(3, 1, .001)[1]
assert abs(T - 2*np.pi/np.sqrt(9.81)) < 1e-4
print("small-amplitude period 2 pi sqrt(h/g) =", round(2*np.pi/np.sqrt(9.81), 5))
print("ALL OK")
