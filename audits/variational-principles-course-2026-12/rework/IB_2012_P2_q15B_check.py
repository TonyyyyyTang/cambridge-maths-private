"""Blind audit check for IB/2012/P2/q15B (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

t, w, A, B, C, D, al, be = sp.symbols('t omega A B C D alpha beta', real=True)
x = sp.Function('x')(t); y = sp.Function('y')(t)

def EL(L, q):
    return sp.simplify(sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, t)), t))

# (i)
L1 = sp.Rational(1,2)*(x.diff(t)**2 + y.diff(t)**2) - sp.Rational(1,2)*w**2*(x**2 + y**2)
print("(i) EL x:", EL(L1, x), "  EL y:", EL(L1, y))
J = x.diff(t)*y - y.diff(t)*x
sub1 = {x.diff(t, 2): -w**2*x, y.diff(t, 2): -w**2*y}
print("(i) dJ/dt on shell:", sp.simplify(J.diff(t).subs(sub1)))
xs = A*sp.cos(w*t) + B*sp.sin(w*t); ys = C*sp.cos(w*t) + D*sp.sin(w*t)
print("(i) general solution satisfies EL:", sp.simplify(xs.diff(t, 2) + w**2*xs), sp.simplify(ys.diff(t, 2) + w**2*ys))
Jg = sp.simplify(sp.expand(sp.trigsimp(xs.diff(t)*ys - ys.diff(t)*xs)))
print("(i) J for general solution:", sp.factor(Jg), " ; minus omega*(BC-AD):", sp.simplify(Jg - w*(B*C - A*D)))

# (ii)
L2 = sp.Rational(1,2)*(x.diff(t)**2 + y.diff(t)**2) - al*x**4/4 - be*x**2*y**2/2 - al*y**4/4
ex, ey = EL(L2, x), EL(L2, y)
print("(ii) EL x:", ex, "  EL y:", ey)
xdd = sp.solve(ex, x.diff(t, 2))[0]; ydd = sp.solve(ey, y.diff(t, 2))[0]
dJ = sp.factor(sp.expand(J.diff(t).subs({x.diff(t, 2): xdd, y.diff(t, 2): ydd})))
print("(ii) dJ/dt on shell:", dJ)
V = al*x**4/4 + be*x**2*y**2/2 + al*y**4/4
print("(ii) V at beta=alpha minus alpha(x^2+y^2)^2/4:", sp.simplify(V.subs(be, al) - al*(x**2 + y**2)**2/4))
# rotational invariance of V iff beta=alpha: dV/dtheta under x->x c - y s, y-> x s + y c at theta=0
th = sp.symbols('theta')
X, Y = sp.symbols('X Y')
Vr = (al*X**4/4 + be*X**2*Y**2/2 + al*Y**4/4).subs({X: x*sp.cos(th) - y*sp.sin(th), Y: x*sp.sin(th) + y*sp.cos(th)}, simultaneous=True)
print("(ii) dV/dtheta at 0:", sp.factor(sp.diff(Vr, th).subs(th, 0)))

# numerical: J drifts for beta != alpha, constant for beta == alpha
def run(a, b):
    f = lambda tt, s: [s[2], s[3], -a*s[0]**3 - b*s[0]*s[1]**2, -a*s[1]**3 - b*s[0]**2*s[1]]
    sol = solve_ivp(f, [0, 10], [1.0, 0.3, 0.2, 0.7], rtol=1e-11, atol=1e-12, dense_output=True)
    ts = np.linspace(0, 10, 2001); s = sol.sol(ts)
    Jn = s[2]*s[1] - s[3]*s[0]
    return Jn.max() - Jn.min()
print("(ii) numerical J range alpha=1,beta=1: %.3e" % run(1, 1))
print("(ii) numerical J range alpha=1,beta=3: %.3e" % run(1, 3))
