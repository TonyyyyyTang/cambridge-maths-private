"""Blind audit check for IB/2025/P3/q4C (Claude Opus 5.5 fresh auditor)."""
import sympy as sp

t, w = sp.symbols('t omega', real=True)
x = sp.Function('x')(t); y = sp.Function('y')(t)
L = sp.Rational(1, 2)*(x.diff(t)**2 + y.diff(t)**2 + 2*sp.sin(w*t)*x.diff(t) - y**2)

def EL(L, q):
    return sp.simplify(sp.diff(L.diff(q.diff(t)), t) - L.diff(q))

ELx, ELy = EL(L, x), EL(L, y)
print("EL_x:", ELx, "= 0")
print("EL_y:", ELy, "= 0")

p, x0, A, B = sp.symbols('p x0 A B', real=True)
xs = x0 + p*t + sp.cos(w*t)/w
ys = A*sp.cos(t) + B*sp.sin(t)
sub = {x: xs, y: ys}
print("general sol (w!=0) residuals:",
      sp.simplify(ELx.subs(x, xs).doit()), sp.simplify(ELy.subs(y, ys).doit()))
print("general sol (w=0) residuals:",
      sp.simplify(ELx.subs(w, 0).subs(x, x0 + p*t).doit()))
# dsolve confirmation
print("dsolve x:", sp.dsolve(ELx, x))
print("dsolve y:", sp.dsolve(ELy, y))

xd, yd = x.diff(t), y.diff(t)
on_shell = {x.diff(t, 2): -w*sp.cos(w*t), y.diff(t, 2): -y}
def ddt(Q):
    return sp.simplify(sp.diff(Q, t).subs(on_shell))

Qs = {
    "p = x' + sin wt": xd + sp.sin(w*t),
    "E_y = (y'^2+y^2)/2": (yd**2 + y**2)/2,
    "x - t(x'+sin wt) - cos(wt)/w": x - t*(xd + sp.sin(w*t)) - sp.cos(w*t)/w,
    "y cos t - y' sin t": y*sp.cos(t) - yd*sp.sin(t),
    "y sin t + y' cos t": y*sp.sin(t) + yd*sp.cos(t),
}
for k, Q in Qs.items():
    print("d/dt[", k, "] on shell =", ddt(Q))
E0 = ((xd**2 + yd**2 + y**2)/2).subs(w, 0)
print("w=0: d/dt[(x'^2+y'^2+y^2)/2] on shell =",
      sp.simplify(sp.diff(E0, t).subs({x.diff(t, 2): 0, y.diff(t, 2): -y})))
Efull = (xd**2 + yd**2 + y**2)/2
print("w general: d/dt[(x'^2+y'^2+y^2)/2] on shell =", ddt(Efull), "(nonzero unless w=0)")

# Noether: generator (dx,dy) -> check delta L = dF/dt off shell
eps = sp.Symbol('eps')
def deltaL(dx, dy):
    Le = L.subs({x: x + eps*dx, y: y + eps*dy}).doit()
    return sp.simplify(sp.diff(Le, eps).subs(eps, 0))
gens = {
    "x-translation (1,0), F=0": ((1, 0), 0),
    "modified time translation (x'+sin wt, y')": ((xd + sp.sin(w*t), yd),
        sp.Rational(1, 2)*(xd + sp.sin(w*t))**2 + (yd**2 - y**2)/2),
    "y-only time translation (0, y')": ((0, yd), (yd**2 - y**2)/2),
    "Galilean boost (t,0)": ((t, 0), x - sp.cos(w*t)/w),
    "(0, cos t)": ((0, sp.cos(t)), -y*sp.sin(t)),
    "(0, sin t)": ((0, sp.sin(t)), y*sp.cos(t)),
}
for k, ((dx, dy), F) in gens.items():
    r = sp.simplify(deltaL(dx, dy) - sp.diff(F, t))
    Q = sp.simplify(L.diff(xd)*dx + L.diff(yd)*dy - F)
    print(f"{k}: deltaL - dF/dt = {r};  Noether Q = {Q};  dQ/dt on shell = {ddt(Q)}")

# Independence of the four integrals: Jacobian wrt (x, x', y, y')
X, XD, Y, YD = sp.symbols('X XD Y YD')
rep = {xd: XD, yd: YD}
four = [Qs["p = x' + sin wt"], Qs["x - t(x'+sin wt) - cos(wt)/w"],
        Qs["y cos t - y' sin t"], Qs["y sin t + y' cos t"]]
four = [q.subs(rep).subs({x: X, y: Y}) for q in four]
J = sp.Matrix([[sp.diff(q, v) for v in (X, XD, Y, YD)] for q in four])
print("det Jacobian of 4 integrals:", sp.simplify(J.det()))
