"""q08: radial reduction, f equation, power solutions, terminating series, numerical spectrum."""
import numpy as np, sympy as sp
from scipy.linalg import eigh_tridiagonal
r, th, ph = sp.symbols('r theta varphi', positive=True)
hb, mu, w, y = sp.symbols('hbar mu omega y', positive=True)
R = sp.Function('R')(r)
lap = lambda g: sp.diff(r**2*sp.diff(g, r), r)/r**2 + sp.diff(sp.sin(th)*sp.diff(g, th), th)/(r**2*sp.sin(th)) + sp.diff(g, ph, 2)/(r**2*sp.sin(th)**2)
for l in range(4):
    for m in range(l + 1):
        Y = sp.assoc_legendre(l, m, sp.cos(th))*sp.exp(sp.I*m*ph)
        ex = lap(R*Y) - Y*(sp.diff(r*R, r, 2)/r - l*(l+1)*R/r**2)
        v = sp.N(ex.doit().subs(R, sp.exp(-r)*(1+r**2)).doit().subs({r: 1.3, th: .7, ph: .4}))
        assert abs(v) < 1e-10
# f equation
l, eps, a = sp.symbols('ell epsilon alpha')
f = sp.Function('f')(y)
chi = f*sp.exp(-y**2/2)
ode = sp.expand(sp.simplify((sp.diff(chi, y, 2) - y**2*chi - l*(l+1)/y**2*chi + eps*chi)*sp.exp(y**2/2)))
assert sp.simplify(ode - (f.diff(y, 2) - 2*y*f.diff(y) + (eps-1-l*(l+1)/y**2)*f)) == 0
op = lambda g, L, e: sp.diff(g, y, 2) - 2*y*sp.diff(g, y) + (e-1-L*(L+1)/y**2)*g
assert sp.simplify(op(y**(l+1), l, 2*l+3)) == 0 and sp.simplify(op(y**(-l), l, 1-2*l)) == 0
sol = sp.solve([a*(a-1)-l*(l+1), eps-1-2*a], [a, eps], dict=True)
assert {(sp.expand(s[a]), sp.expand(s[eps])) for s in sol} == {(l+1, 2*l+3), (-l, 1-2*l)}
# terminating series from the recurrence a_{n+2}(n+2)(n+2l+3) = (2n+2l+3-eps) a_n
for L in range(5):
    for k in range(5):
        e = 2*L+3+4*k; c = sp.Integer(1); g = 0
        for n in range(0, 2*k+2, 2):
            g += c*y**(L+1+n); c = c*sp.Rational(2*n+2*L+3-e, (n+2)*(n+2*L+3))
        assert c == 0 and sp.expand(op(g, L, e)) == 0
        lag = y**(L+1)*sp.assoc_laguerre(k, L+sp.Rational(1, 2), y**2)
        assert sp.expand(g*lag.coeff(y, L+1) - lag) == 0 or sp.simplify(g/lag - (g/lag).subs(y, 1)) == 0
# numerical spectrum, chi(0)=0:  eps = 4k+2l+3
N = 6000; h = 10/N; x = h*np.arange(1, N)
for L in range(5):
    ev = eigh_tridiagonal(2/h**2 + x**2 + L*(L+1)/x**2, -np.ones(N-2)/h**2, select='i', select_range=(0, 3))[0]
    assert np.allclose(ev, [4*k+2*L+3 for k in range(4)], atol=2e-3), (L, ev)
for M in range(12):
    ls = range(M, -1, -2); assert sum(2*q+1 for q in ls) == (M+1)*(M+2)//2
print("f'' - 2y f' + (2E/hbar w - 1 - l(l+1)/y^2) f = 0; powers l+1 and -l; E=(2k+l+3/2) hbar w; degeneracy (N+1)(N+2)/2")
print("PASS q08")
