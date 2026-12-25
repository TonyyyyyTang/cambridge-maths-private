"""Maximise area numerically over general polylines (not only graphs) and compare with the arc formula."""
import numpy as np
from scipy.optimize import brentq, minimize
def arc(a, l):
    th = brentq(lambda t: np.sin(t)/t - a/l, 1e-9, np.pi/2)
    R = l/(2*th)
    return th, R, R*R*(th-np.sin(th)*np.cos(th))
N = 40
for a, l in [(1, 1.1), (1, 1.3), (2, 3.0)]:
    th, R, A = arc(a, l)
    assert 0 < th < np.pi/2 and abs(2*R*np.sin(th)-a) < 1e-9
    assert abs(A - (l*R/2 - a/2*np.sqrt(R*R-a*a/4))) < 1e-12
    # quadrature of the claimed profile: length and area
    x = -a/2 + a*(np.arange(200000)+.5)/200000
    y = np.sqrt(R*R-x*x)-np.sqrt(R*R-a*a/4)
    assert abs(y.mean()*a-A) < 1e-8 and abs((R/np.sqrt(R*R-x*x)).mean()*a-l) < 1e-6
    # unknown segment directions phi_i, equal segment lengths l/N, must close up on (a,0)
    d = l/N
    def pts(p):
        return np.r_[0, np.cumsum(d*np.cos(p))], np.r_[0, np.cumsum(d*np.sin(p))]
    def area(p):
        X, Y = pts(p); return np.sum((X[1:]-X[:-1])*(Y[1:]+Y[:-1])/2)
    cons = [dict(type='eq', fun=lambda p: d*np.cos(p).sum()-a), dict(type='eq', fun=lambda p: d*np.sin(p).sum())]
    rng = np.random.default_rng(1); best = -9
    for k in range(3):
        r = minimize(lambda p: -area(p), np.linspace(1,-1,N)+.3*rng.normal(size=N), constraints=cons, method='SLSQP', options=dict(maxiter=400))
        if r.success: best = max(best, -r.fun)
    print(f"a={a} l={l}: theta={th:.6f} R={R:.6f} arc area={A:.6f}; best {N}-segment polyline={best:.6f}")
    assert best <= A+1e-6 and A-best < 3e-3*A
print("PASS")
