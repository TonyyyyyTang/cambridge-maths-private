"""Blind audit check for IB/methods/sheet-4/qx21 (catenary).
Claude Opus 5.5 fresh auditor subagent, 2026-12-13."""
import sympy as sp
import numpy as np
from scipy.optimize import brentq, minimize

x, lam, c, x0, a, t = sp.symbols('x lambda c x0 a t', real=True)
y = sp.Function('y')
f = sp.Function('f')
Ys, P = sp.symbols('Y P')

# 1. first integral: d/dx (f - y' f_p) = y' * (f_y - d/dx f_p) for general f(y, y')
fy = f(y(x), y(x).diff(x))
yp = y(x).diff(x)
H = fy - yp*sp.diff(fy, yp)
EL = sp.diff(fy, y(x)) - sp.diff(sp.diff(fy, yp), x)
print("1. d/dx(f - y'f_y') - y'(f_y - d/dx f_y') =", sp.simplify(sp.diff(H, x) - yp*EL))

# 2. E-L for (y - lambda) sqrt(1+y'^2); catenary y = lambda + c cosh((x-x0)/c) satisfies it
Fl = (Ys - lam)*sp.sqrt(1 + P**2)
sub = {Ys: y(x), P: y(x).diff(x)}
ELc = sp.diff(Fl, Ys).subs(sub) - sp.diff(sp.diff(Fl, P).subs(sub), x)
cat = lam + c*sp.cosh((x - x0)/c)
r = ELc.subs(y(x), cat).doit()
for cv in (sp.Rational(3, 2), -sp.Rational(3, 2)):
    rr = sp.simplify(r.subs(c, cv).rewrite(sp.exp))
    print(f"2. E-L residual on catenary, c={cv}:", rr)
# first integral (y-lambda)/sqrt(1+y'^2) = c
FI = ((cat - lam)/sp.sqrt(1 + sp.diff(cat, x)**2))
print("   (y-lambda)/sqrt(1+y'^2) at c=3/2, x=0.37, x0=0.1:", sp.N(FI.subs({c: sp.Rational(3, 2), x: 0.37, x0: 0.1})))
print("   (y-lambda)/sqrt(1+y'^2) at c=-3/2, x=0.37, x0=0.1:", sp.N(FI.subs({c: -sp.Rational(3, 2), x: 0.37, x0: 0.1})))
# general solution of Y'' = Y/c^2 with Y^2 - c^2 Y'^2 = c^2
al, be = sp.symbols('alpha beta')
Yg = al*sp.exp(x/c) + be*sp.exp(-x/c)
print("   Y^2 - c^2 Y'^2 for Y = alpha e^{x/c} + beta e^{-x/c}:", sp.simplify(Yg**2 - c**2*sp.diff(Yg, x)**2))

# 3. length of symmetric catenary (x0 = 0) on [-a,a]
cp = sp.Symbol('cp', positive=True); ap = sp.Symbol('ap', positive=True)
print("3. 1 + sinh^2 - cosh^2 =", sp.simplify(1 + sp.sinh(x/cp)**2 - sp.cosh(x/cp)**2), "(cosh>0, so sqrt(1+y'^2) = cosh(x/c))")
Lsym = sp.integrate(sp.cosh(x/cp), (x, -ap, ap))
print("   length =", sp.simplify(Lsym), " (equation: c sinh(a/c) = L)")
num_len = sp.N(sp.Integral(sp.sqrt(1 + sp.sinh(x/2)**2), (x, -3, 3)))
print("   numeric check a=3, c=2: integral =", num_len, " 2c sinh(a/c) =", sp.N(4*sp.sinh(sp.Rational(3, 2))))

# 4. g(t) = sinh t / t strictly increasing on t>0, g(0+) = 1, g -> oo
g = sp.sinh(t)/t
h = t*sp.cosh(t) - sp.sinh(t)
print("4. g' * t^2 =", sp.simplify(sp.diff(g, t)*t**2 - h), "+ h,  h' =", sp.simplify(sp.diff(h, t)), " h(0) =", h.subs(t, 0))
print("   lim_{t->0+} g =", sp.limit(g, t, 0, '+'), ", lim_{t->oo} g =", sp.limit(g, t, sp.oo))
ts = np.linspace(1e-4, 30, 300001)
gs = np.sinh(ts)/ts
print("   numerically monotone on (0,30]:", bool(np.all(np.diff(gs) > 0)))

# 5. numeric: a = 1, L = 1.5, b = 0; compare with direct constrained minimisation of discretised energy
av, Lv, bv = 1.0, 1.5, 0.0
tt = brentq(lambda s: np.sinh(s)/s - Lv/av, 1e-9, 50)
cv = av/tt
y0v = bv - cv*np.cosh(av/cv)
print(f"5. a={av}, L={Lv}: c = {cv:.10f}, y0 = {y0v:.10f}, check c sinh(a/c) = {cv*np.sinh(av/cv):.12f}")
# also c -> -c solves the even equation c sinh(a/c) = L
print(f"   (-c) sinh(a/(-c)) = {(-cv)*np.sinh(av/(-cv)):.12f}  (negative root = inverted arch)")
N = 200
xs = np.linspace(-av, av, N + 1)
def energy(yint):
    yy = np.concatenate([[bv], yint, [bv]])
    ds = np.hypot(np.diff(xs), np.diff(yy))
    return np.sum(0.5*(yy[1:] + yy[:-1])*ds)
def length(yint):
    yy = np.concatenate([[bv], yint, [bv]])
    return np.sum(np.hypot(np.diff(xs), np.diff(yy))) - 2*Lv
y_init = -0.8*np.cos(np.pi*xs[1:-1]/2)
res = minimize(energy, y_init, constraints=[{'type': 'eq', 'fun': length}], method='SLSQP',
               options={'maxiter': 2000, 'ftol': 1e-14})
ycat = y0v + cv*np.cosh(xs[1:-1]/cv)
print(f"   SLSQP success={res.success}; max |discrete minimiser - catenary| = {np.max(np.abs(res.x - ycat)):.2e}")
E_hang = energy(ycat); E_arch = energy(2*bv - ycat)
print(f"   energy hanging (c>0) = {E_hang:.6f}, arch (c<0) = {E_arch:.6f}")
