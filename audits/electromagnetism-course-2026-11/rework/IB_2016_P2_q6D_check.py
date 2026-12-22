"""Biot-Savart superposition of line currents on each shell, against the Ampere answers."""
import numpy as np, sympy as sp

def shell_field(R, I, x, y, n=4000):          # mu0 = 1, field of n equal line currents on radius R
    t = 2*np.pi*(np.arange(n)+0.5)/n
    dx, dy = x-R*np.cos(t), y-R*np.sin(t)
    d2 = dx**2+dy**2
    return np.array([np.sum(-dy/d2), np.sum(dx/d2)])*(I/n)/(2*np.pi)

a, b, I = 1.0, 2.0, 1.7
for sign, enc in ((+1, (0, 1, 2)), (-1, (0, 1, 0))):
    for region, radii in enumerate(((0.05, 0.4, 0.9), (1.1, 1.5, 1.9), (2.1, 3.0, 10.0))):
        for r in radii:
            for th in (0.3, 2.0, 4.4):
                B = shell_field(a, I, r*np.cos(th), r*np.sin(th))+shell_field(b, sign*I, r*np.cos(th), r*np.sin(th))
                er, et = np.array([np.cos(th), np.sin(th)]), np.array([-np.sin(th), np.cos(th)])
                assert abs(B@er) < 1e-10
                assert abs(B@et-enc[region]*I/(2*np.pi*r)) < 1e-10

# curl-free and divergence-free away from the shells; surface-current jumps
r, a_, b_, I_, m = sp.symbols('r a b I mu0', positive=True)
B1 = m*I_/(2*sp.pi*r)
assert sp.simplify(sp.diff(r*B1, r)/r) == 0
assert sp.simplify(B1.subs(r, a_)-m*I_/(2*sp.pi*a_)) == 0                       # jump at a = mu0 K_a
assert sp.simplify((2*B1-B1).subs(r, b_)-m*I_/(2*sp.pi*b_)) == 0                # (b) jump at b
assert sp.simplify((0-B1).subs(r, b_)+m*I_/(2*sp.pi*b_)) == 0                   # (c) jump at b
print("PASS IB_2016_P2_q6D: Biot-Savart shells give 0, mu0 I/(2 pi r), mu0 I/(pi r) and 0, mu0 I/(2 pi r), 0")
