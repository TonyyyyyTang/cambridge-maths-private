"""Blind audit checks, IB/2014/P4/q15F: cone 3(x^2+y^2)=z^2, z>0."""
import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
r, t, p = sp.symbols('rho theta phi', positive=True)
s = sp.Matrix([r/2*sp.cos(t), r/2*sp.sin(t), sp.sqrt(3)*r/2])
assert sp.simplify(3*(s[0]**2+s[1]**2)-s[2]**2) == 0
a, b = s.diff(r), s.diff(t)
E, F, G = [sp.simplify(x) for x in (a.dot(a), a.dot(b), b.dot(b))]
assert (E, F, G) == (1, 0, r**2/4)
print("sigma(rho,theta): E,F,G =", E, F, G, "; with theta=2 phi: d rho^2 + rho^2 d phi^2")
q = s.subs(t, 2*p); a, b = q.diff(r), q.diff(p)
assert [sp.simplify(x) for x in (a.dot(a), a.dot(b), b.dot(b))] == [1, 0, r**2]
n = a.cross(b); assert sp.simplify(n.dot(n)) == sp.simplify(r**2)
print("|sigma_rho x sigma_phi|^2 =", sp.simplify(n.dot(n)), "(nonzero, so regular)")
# straight line at distance d from 0 solves the geodesic equations on the cone
u, d, c = sp.symbols('u d c', positive=True)
R = sp.sqrt(u**2+d**2); Ph = sp.atan(u/d)
assert sp.simplify(sp.diff(R, u, 2)-R*sp.diff(Ph, u)**2) == 0 and sp.simplify(sp.diff(R**2*sp.diff(Ph, u), u)) == 0
print("developed straight lines satisfy rho''=rho phi'^2, (rho^2 phi')'=0")
# Independent count of geodesics P->Q: shoot from P with the ODE in many directions, theta tracked mod 2 pi.
def rhs(_, y):
    R, T, dR, dT = y
    return [dR, dT, R*dT**2/4, -2*dR*dT/R]
through = set()
def count(r1, r2, dth):
    found = set()
    through.clear()
    for al in np.linspace(-np.pi, np.pi, 73)[1:]:
        if abs(abs(al)-np.pi) < .02: continue           # aimed at the vertex
        def f(z):
            L, a = z
            if not .01 < L < 12 or abs(np.sin(a)) < 1e-9 and np.cos(a) < 0 and L >= r1: return [9, 9]
            y = solve_ivp(rhs, (0, L), [r1, 0, np.cos(a), 2*np.sin(a)/r1], rtol=1e-9, atol=1e-10).y[:, -1]
            return [y[0]-r2, 2*np.sin((y[1]-dth)/2)]
        for L0 in (1., 2.5):
            try: o = least_squares(f, [L0, al], xtol=1e-11, ftol=1e-11)
            except Exception: continue
            if o.cost < 1e-14:
                L, a = o.x; a = (a+np.pi) % (2*np.pi)-np.pi
                # distance from the vertex to the developed segment; a path through the vertex leaves S
                w = np.linspace(0, L, 20001)
                if np.min(np.hypot(r1+w*np.cos(a), w*np.sin(a))) < 1e-3: through.add((round(L, 4), round(abs(a), 4))); continue
                found.add((round(L, 4), round(a, 4)+0.0))
    return sorted(found)
for r1, r2, dth in [(1, 1, np.pi), (1, 2, 1.), (1, 2, 0.)]:
    g = count(r1, r2, dth); print(f"rho=({r1},{r2}) dtheta={dth:.4f}: {len(g)} geodesic(s), (length, angle):", g, "; rejected, hits vertex:", sorted(through))
    exact = [np.sqrt(r1**2+r2**2-2*r1*r2*np.cos(D/2)) for D in ({dth, dth-2*np.pi} if dth else {0.})]
    assert len(g) == (1 if dth == 0 else 2)
    assert np.allclose(sorted(x[0] for x in g), sorted(exact), atol=2e-4)
print("PASS")
