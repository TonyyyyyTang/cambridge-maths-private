"""Weak-form tests: int phi Lap(eta) = <source, eta> for eta vanishing on y=0,a and decaying."""
import numpy as np
from scipy.integrate import quad
a, b, c = 1.4, 0.35, 0.5
def simpson_grid(lo, hi, m):
    x, w = np.polynomial.legendre.leggauss(m); return (hi-lo)/2*x+(hi+lo)/2, (hi-lo)/2*w
def panels(edges, m):
    P = [simpson_grid(p, q, m) for p, q in zip(edges, edges[1:])]
    return np.concatenate([p[0] for p in P]), np.concatenate([p[1] for p in P])
# test function eta = exp(-(x-.2)^2) * S(y), S = y(a-y)(1+y)
def eta(x, y): return np.exp(-(x-.2)**2)*y*(a-y)*(1+y)
def lap(x, y):
    S = y*(a-y)*(1+y); S2 = 2*(a-1) - 6*y     # S = a y+(a-1)y^2-y^3
    e = np.exp(-(x-.2)**2); return e*((4*(x-.2)**2-2)*S + S2)
def series(x, y, gn, x0=0.0):
    n = np.arange(1, len(gn)+1)
    return -(a*gn/(2*np.pi*n))[None, :]*np.exp(-n*np.pi*np.abs(x-x0)[:, None]/a) @ np.sin(np.pi*np.outer(n, y)/a)
# (1) smooth g
g = lambda y: np.sin(np.pi*y/a)*np.exp(y)
gn = np.array([2/a*quad(lambda y: g(y)*np.sin(n*np.pi*y/a), 0, a, limit=300)[0] for n in range(1, 61)])
x, wx = panels([-6, -3, -1, -.3, 0, .3, 1, 3, 6.4], 24); y, wy = panels([0, a/2, a], 30)
X, Y = np.meshgrid(x, y, indexing='ij')
lhs = wx @ (series(x, y, gn)*lap(X, Y)) @ wy
rhs = quad(lambda y: g(y)*eta(0, y), 0, a)[0]
print("smooth g:", lhs, rhs); assert abs(lhs-rhs) < 1e-4
# (2) Green's function: series vs closed form, then weak form
def closed(x, y):
    C = np.cosh(np.pi*(x-b)/a)
    return np.log((C-np.cos(np.pi*(y-c)/a))/(C-np.cos(np.pi*(y+c)/a)))/(4*np.pi)
n = np.arange(1, 400); gn = 2/a*np.sin(n*np.pi*c/a)
xs = np.array([-1., .1, .5, 1.2]); ys = np.array([.1, .5, .9, 1.3])
Xs, Ys = np.meshgrid(xs, ys, indexing='ij')
assert np.abs(series(xs, ys, gn, b)-closed(Xs, Ys)).max() < 1e-10
geo = [0]+[2.0**-k for k in range(14, -1, -1)]
ex = sorted({b-6, b-3}|{b-s for s in geo}|{b+s for s in geo}|{b+3, b+6})
ey = sorted({0, a}|{c-s*c for s in geo}|{c+s*(a-c) for s in geo})
x, wx = panels(ex, 12); y, wy = panels(ey, 12); X, Y = np.meshgrid(x, y, indexing='ij')
lhs = wx @ (closed(X, Y)*lap(X, Y)) @ wy
print("Green:", lhs, eta(b, c)); assert abs(lhs-eta(b, c)) < 1e-5
print("PASS")
