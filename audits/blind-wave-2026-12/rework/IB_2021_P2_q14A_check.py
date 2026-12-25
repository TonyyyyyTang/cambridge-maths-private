import sympy as sp, numpy as np
from scipy.integrate import quad
x, y = sp.symbols('x y', positive=True)
at = sp.atan
u = (2*at(x/y)+at((1-x)/y)-at((1+x)/y))/sp.pi
w = 1+(at((1-x)/y)-at((1+x)/y)+at((1-y)/x)-at((1+y)/x))/sp.pi
assert sp.simplify(sp.diff(w, x, 2)+sp.diff(w, y, 2)) == 0
assert sp.simplify(sp.diff(u, x, 2)+sp.diff(u, y, 2)) == 0
uf, wf = sp.lambdify((x, y), u), sp.lambdify((x, y), w)
for k in (.3, 2.7, -5.):
    re = 0; im = -2*quad(lambda s: np.sin(k*s), 0, 1)[0]
    assert abs(im-2*(np.cos(k)-1)/k) < 1e-12
for X, lam in ((.4, .7), (2., .3)):
    g = quad(lambda k: np.exp(-lam*k)*np.cos(k*X), 0, 60/lam, limit=400)[0]/np.pi
    assert abs(g-lam/np.pi/(X*X+lam*lam)) < 1e-9
def ui(X, Y): return 4*X*Y/np.pi*quad(lambda v: v/(((X-v)**2+Y*Y)*((X+v)**2+Y*Y)), 0, 1, points=[min(X, 1)])[0]
# u directly as inverse sine transform: (2/pi) int (1-cos k)/k e^{-ky} sin kx dk
def us(X, Y): return 2/np.pi*quad(lambda k: (1-np.cos(k))/k*np.exp(-k*Y)*np.sin(k*X), 0, 45/Y, limit=2000)[0]
for X, Y in ((.3, .4), (1.2, .5), (.9, 1.7), (3, .8)):
    assert abs(ui(X, Y)-uf(X, Y)) < 1e-9 and abs(us(X, Y)-uf(X, Y)) < 1e-8
    assert abs(ui(X, Y)+ui(Y, X)-wf(X, Y)) < 1e-9
e = 1e-7
for s in (.2, .7, .99): assert abs(wf(s, e)-1) < 1e-4 and abs(wf(e, s)-1) < 1e-4
for s in (1.01, 1.5, 6): assert abs(wf(s, e)) < 1e-4 and abs(wf(e, s)) < 1e-4
for s in (.3, 2): assert abs(wf(1e6, s)) < 1e-5 and abs(wf(s, 1e6)) < 1e-5
print("transforms, u (integral, sine-transform and arctan forms), w: Laplace + boundary + decay all pass")
print("w(1,1) =", wf(1., 1.), "; 1-(2/pi)atan 2 =", 1-2/np.pi*np.arctan(2))
