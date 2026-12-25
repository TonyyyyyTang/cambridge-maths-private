import numpy as np, sympy as sp
from scipy.optimize import minimize
x, Y, p = sp.symbols('x Y p'); y = sp.Function('y')(x); c = sp.Function('c')
# test with several concrete c and y
for cf in (lambda u: u, lambda u: sp.exp(u)+1, lambda u: 2+sp.sin(u)):
    for yf in (1+x**2, sp.cosh(x), 2+x**3):
        def conc(e): return e.subs(y, yf).doit().replace(c, cf).doit()
        G = sp.sqrt(1+p**2)/cf(Y); ss = {Y: yf, p: sp.diff(yf, x)}
        e = sp.diff(sp.diff(G, p).subs(ss), x)-sp.diff(G, Y).subs(ss)
        t = (cf(yf)*sp.diff(yf, x, 2)+sp.diff(cf(Y), Y).subs(Y, yf)*(1+sp.diff(yf, x)**2))/(cf(yf)**2*(1+sp.diff(yf, x)**2)**sp.Rational(3, 2))
        assert abs(float((e-t).subs(x, 0.37))) < 1e-12
print("Euler-Lagrange expression = [c y''+c'(1+y'^2)]/(c^2(1+y'^2)^{3/2}): OK")
sol = sp.sqrt(x-x**2)
assert sp.simplify(sol*sp.diff(sol, x, 2)+1+sp.diff(sol, x)**2) == 0
print("y=sqrt(x(1-x)) solves y y''+1+y'^2=0, ends", sol.subs(x, 0), sol.subs(x, 1))
# direct minimisation of time between interior points (0.1,0.3),(0.9,0.3)
N = 80; xs = np.linspace(.1, .9, N+1); h = xs[1]-xs[0]
def T(v):
    q = np.concatenate([[.3], v, [.3]]); d = np.diff(q)
    return np.sum(np.hypot(h, d)/((q[1:]+q[:-1])/2))
r = minimize(T, .3*np.ones(N-1), method='BFGS', options={'gtol': 1e-8, 'maxiter': 3000})
err = abs(r.x-np.sqrt(xs[1:-1]*(1-xs[1:-1]))).max()
a = np.arctan2(.3, .4); exact = -2*np.log(np.tan(a/2))
print("direct minimiser vs semicircle, max error", err, " time", r.fun, "exact", exact); assert err < 1e-3 and abs(r.fun-exact) < 1e-3
print("OK")
