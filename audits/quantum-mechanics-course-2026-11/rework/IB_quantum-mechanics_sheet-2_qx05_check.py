"""Blind audit check: <T>>0, <[H,A]>=0, <p>=0, virial theorem 2<T>=n<V>."""
import sympy as sp, numpy as np
from scipy.linalg import eigh_tridiagonal
x, hb, m = sp.symbols('x hbar m', positive=True); k, n = sp.symbols('k n', real=True)
f = sp.Function('f')(x); V = k*x**n
p = lambda g: -sp.I*hb*sp.diff(g, x)
H = lambda g: p(p(g))/(2*m) + V*g
com = lambda A: sp.expand(H(A(f)) - A(H(f)))
assert sp.simplify(com(lambda g: x*g) + sp.I*hb/m*p(f)) == 0                  # [H,x]=-i hbar p/m
assert sp.simplify(com(lambda g: x*p(g)) - (-2*sp.I*hb*p(p(f))/(2*m) + sp.I*hb*n*V*f)) == 0
T, W, En = sp.symbols('T W E')
s = sp.solve([2*T-n*W, T+W-En], [T, W], dict=True)[0]
assert sp.simplify(s[T]-n*En/(n+2)) == 0 and sp.simplify(s[W]-2*En/(n+2)) == 0
# numerics (hbar=m=1): even powers on the line, and n=1 on the half line with a wall at 0
def levels(Vf, a, b, N=6001, cnt=4):
    X = np.linspace(a, b, N+2)[1:-1]; h = X[1]-X[0]
    e, v = eigh_tridiagonal(1/h**2+Vf(X), -.5*np.ones(N-1)/h**2, select='i', select_range=(0, cnt-1))
    for j in range(cnt):
        u = np.r_[0, v[:, j], 0]/np.sqrt(h)
        yield e[j], .5*np.sum(np.diff(u)**2)/h, np.sum(Vf(X)*u[1:-1]**2)*h
for nn, a, b in ((2, -10, 10), (4, -6, 6), (6, -4.5, 4.5), (1, 0, 22)):
    for e, t, v in levels(lambda s: .8*s**nn, a, b):
        assert t > 0 and e > 0 and abs(t+v-e) < 1e-6*e
        assert abs(2*t-nn*v) < 2e-4*e and abs(t-nn*e/(nn+2)) < 2e-4*e
# n=-1 on the half line, exact: psi = x e^{-x/a}, T=-E
K =sp.symbols('K', positive=True); a = hb**2/(m*K); psi = x*sp.exp(-x/a)
Nn = sp.integrate(psi**2, (x, 0, sp.oo))
t = sp.simplify(sp.integrate(hb**2/(2*m)*psi.diff(x)**2, (x, 0, sp.oo))/Nn)
v = sp.simplify(sp.integrate(-K*x*sp.exp(-2*x/a), (x, 0, sp.oo))/Nn)
assert sp.simplify(2*t+v) == 0 and sp.simplify(t+(t+v)) == 0
print('PASS sheet-2 qx05: commutators, virial theorem for n=1,2,4,6,-1, <T>>0')
