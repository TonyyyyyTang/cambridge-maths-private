"""Blind audit check: L U' + U^2/2 = g h, U(0) = 0."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

t, L, g, h = sp.symbols('t L g h', positive=True)
c = sp.sqrt(2*g*h)
U = c*sp.tanh(c*t/(2*L))
assert sp.simplify(L*sp.diff(U, t) + U**2/2 - g*h) == 0
assert U.subs(t, 0) == 0 and sp.simplify(sp.diff(U, t).subs(t, 0) - g*h/L) == 0
print('ODE, U(0)=0, initial acceleration gh/L: ok')
assert sp.simplify((sp.tanh(1) - (sp.E**2 - 1)/(sp.E**2 + 1)).rewrite(sp.exp)) == 0
assert sp.simplify(U.subs(t, 2*L/c)/c - sp.tanh(1)) == 0
print('tanh 1 = (e^2-1)/(e^2+1) =', sp.N(sp.tanh(1), 8))

for gv in (9.8, 9.81, 10.0):
    print('g =', gv, ' c = %.4f m/s, T = 2L/c = %.4f s' % (np.sqrt(2*gv*1.8), 18/np.sqrt(2*gv*1.8)))
Lv, gv, hv = 9.0, 9.81, 1.8
cv = np.sqrt(2*gv*hv)
ev = lambda s, z: z[0] - np.tanh(1)*cv
s = solve_ivp(lambda s, z: [(gv*hv - z[0]**2/2)/Lv], (0, 10), [0.0], events=ev, rtol=1e-11, atol=1e-12)
print('numerical time to reach 0.7616 c: %.6f' % s.t_events[0][0])
assert abs(s.t_events[0][0] - 2*Lv/cv) < 1e-6

# size of the neglected terms: tube radius a = 1 cm, cylindrical tank radius 0.4 m.
a, Rt = 0.01, 0.4
s2 = solve_ivp(lambda s, z: [(gv*z[1] - z[0]**2/2*(1 - (a/Rt)**4))/(Lv + a), -z[0]*(a/Rt)**2],
               (0, 10), [0.0, hv], events=ev, rtol=1e-11, atol=1e-12)
T2 = s2.t_events[0][0]
print('with falling level, surface speed and entry length ~a: %.4f s' % T2)
assert abs(T2/(2*Lv/cv) - 1) < 0.02
print('ALL OK')
