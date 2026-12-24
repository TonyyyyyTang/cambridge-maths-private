"""Blind audit check: IB/complex-methods/sheet-3/qx27 (transform convention e^{-ikx})."""
import numpy as np
import sympy as sp
from scipy.integrate import quad, dblquad

x, k, z = sp.symbols('x k z', real=True)
N = sp.symbols('N', positive=True, integer=True)
mu = sp.symbols('mu', real=True)
s = sp.symbols('sigma', positive=True)

# 1. moments <X^n> = i^n ft^(n)(0), ft computed directly from the densities
dens = {'exp(2) on x>0': (2*sp.exp(-2*x), 0, sp.oo), 'asymmetric 2x on (0,1)': (2*x, 0, 1)}
for name, (f, a, b) in dens.items():
    for n in range(5):
        mom = sp.integrate(x**n*f, (x, a, b))
        # exact transform via its defining integral, differentiated under the integral at k=0
        if b == sp.oo:
            ft = 2/(2 + sp.I*k)
            assert abs(complex(ft.subs(k, 0.7)) - (quad(lambda t: 2*np.exp(-2*t)*np.cos(.7*t), 0, np.inf)[0]
                       - 1j*quad(lambda t: 2*np.exp(-2*t)*np.sin(.7*t), 0, np.inf)[0])) < 1e-8
            d0 = sp.diff(ft, k, n).subs(k, 0)
        else:
            ft = 2*((1 + sp.I*k)*sp.exp(-sp.I*k) - 1)/k**2
            val = quad(lambda t: 2*t*np.cos(.7*t), 0, 1)[0] - 1j*quad(lambda t: 2*t*np.sin(.7*t), 0, 1)[0]
            assert abs(complex(ft.subs(k, 0.7)) - val) < 1e-10
            d0 = sp.factorial(n)*sp.series(ft, k, 0, 7).removeO().coeff(k, n)
        assert sp.simplify(sp.I**n*d0 - mom) == 0, (name, n)
    print('moments n=0..4 ok:', name)

# 2. density of a sum = convolution; transform is the product (exp(1)+exp(2))
g = sp.integrate(sp.exp(-x)*2*sp.exp(-2*(z - x)), (x, 0, z))
zz = 1.3
P = dblquad(lambda b, a: np.exp(-a)*2*np.exp(-2*b), 0, zz, 0, lambda a: zz - a)[0]
t = sp.symbols('t', positive=True)
G = sp.integrate(sp.simplify(g.subs(z, t)), (t, 0, sp.Rational(13, 10)))
assert abs(float(G) - P) < 1e-9
gn = sp.lambdify(z, g, 'numpy')
for kk in (-1.1, 0.4, 2.0):
    lhs = quad(lambda u: gn(u)*np.cos(kk*u), 0, 60, limit=400)[0] - 1j*quad(lambda u: gn(u)*np.sin(kk*u), 0, 60, limit=400)[0]
    assert abs(lhs - (1/(1 + 1j*kk))*(2/(2 + 1j*kk))) < 1e-7
print('distribution function of X1+X2 and product of transforms ok')

# 3. inversion of ft^N: exp(1), N=4 -> gamma density z^3 e^{-z}/3!; uniform(0,1), N=4 -> Irwin-Hall
def inv(ft, n, zv, K):
    return quad(lambda q: (np.exp(1j*q*zv)*ft(q)**n).real/np.pi, 0, K, limit=4000)[0]
for zv in (0.5, 2.0, 5.0):
    assert abs(inv(lambda q: 1/(1 + 1j*q), 4, zv, 400) - zv**3*np.exp(-zv)/6) < 1e-6
uf = lambda q: 1.0 if q == 0 else (1 - np.exp(-1j*q))/(1j*q)
ih = lambda v: sum((-1)**j*float(sp.binomial(4, j))*max(v - j, 0)**3 for j in range(5))/6
for zv in (0.5, 2.0, 3.1):
    assert abs(inv(uf, 4, zv, 400) - ih(zv)) < 1e-6
print('inversion formula for h ok (gamma, Irwin-Hall)')

# 4. general derivative calculation, symbolic N
F = sp.Function('F')
h = F(k)**N
sub = lambda e: e.subs(sp.Derivative(F(k), (k, 2)), -(s**2 + mu**2)).subs(sp.Derivative(F(k), k), -sp.I*mu).subs(F(k), 1)
m1 = sp.simplify(sp.I*sub(sp.diff(h, k)))
m2 = sp.simplify(sp.I**2*sub(sp.diff(h, k, 2)))
var = sp.simplify(sp.expand(m2 - m1**2))
assert sp.simplify(m1 - N*mu) == 0 and sp.simplify(var - N*s**2) == 0
print('<Z> =', m1, '; Var Z =', var)
print('ALL OK')
