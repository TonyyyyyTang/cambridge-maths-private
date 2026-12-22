"""Blind audit check, IB 2020 P2 15D."""
import sympy as sp, numpy as np
from scipy.integrate import quad
mu, K, I = sp.symbols('mu0 K I', positive=True)
ex, ey, ez = (sp.Matrix(v) for v in ([1,0,0],[0,1,0],[0,0,1]))
Bp, Bm = -mu*K/2*ey, mu*K/2*ey
assert sp.simplify(ez.cross(Bp) - ez.cross(Bm) - mu*K*ex) == sp.zeros(3,1)
assert ez.dot(Bp - Bm) == 0
# (a) superpose infinite wires K dy' along x at height z: B_y = -mu0 K z/(2 pi) int dy'/(y'^2+z^2)
z = sp.symbols('z', positive=True); yp = sp.symbols("y'", real=True)
assert sp.simplify(-mu*K*z/(2*sp.pi)*sp.integrate(1/(yp**2+z**2), (yp,-sp.oo,sp.oo)) + mu*K/2) == 0

# (b)
r, th, a = sp.symbols('r theta alpha', positive=True)
flux = sp.integrate(I/(4*sp.pi*r**2)*2*sp.pi*r**2*sp.sin(a), (a,0,th))
B = mu*flux/(2*sp.pi*r*sp.sin(th))
target = mu*I/(4*sp.pi*r)*sp.tan(th/2)
for v in (0.1, 0.7, 1.3, 1.55):
    assert abs(sp.N((B-target).subs({mu:1,I:1,r:1.7,th:v}))) < 1e-12
# curl of target e_phi = mu0 * displacement current, no theta component
cr = sp.diff(sp.sin(th)*target, th)/(r*sp.sin(th))
cth = -sp.diff(r*target, r)/r
assert sp.simplify(cth) == 0
for v in (0.1, 0.7, 1.3, 1.55):
    assert abs(sp.N((cr - mu*I/(4*sp.pi*r**2)).subs({mu:1,I:1,r:1.7,th:v}))) < 1e-12
# jump at the plane with the field -cot(theta/2) below: e_z x e_phi = -e_rho, K = -I/(2 pi rho) e_rho
below = -mu*I/(4*sp.pi*r)*sp.cot(th/2)
jump = -(target - below).subs(th, sp.pi/2)
assert sp.simplify(jump - mu*(-I/(2*sp.pi*r))) == 0
# independent: Biot-Savart over the plane current K = -I/(2 pi rho') e_rho' (mu0=I=1)
def bs(rho, z):
    # periodic trapezium rule in the angle, adaptive quadrature in the radius
    al = np.linspace(0, 2*np.pi, 1200, endpoint=False)
    f = lambda s: np.mean(np.cos(al)/(rho**2+s**2-2*rho*s*np.cos(al)+z**2)**1.5)*2*np.pi
    v = quad(f, 0, 2*rho+2, points=[rho], limit=300)[0] + quad(f, 2*rho+2, np.inf, limit=300)[0]
    return z*v/(8*np.pi**2)
for R, t in ((1.0,0.4),(2.0,1.0),(0.7,1.4)):
    e = np.tan(t/2)/(4*np.pi*R)
    assert abs(bs(R*np.sin(t), R*np.cos(t)) - e) < 1e-7*e, (R, t)
print("PASS: sheet field and jump; cap flux, curl, plane jump and Biot-Savart all give mu0 I tan(theta/2)/(4 pi r)")
