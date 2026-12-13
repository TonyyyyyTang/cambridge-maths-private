"""Blind audit check for IB/2025/P2/q12.1G (Claude Opus 5.5 fresh auditor).
Supplements the proofs in IB_2025_P2_q12.1G.md."""
import numpy as np
import sympy as sp
from math import factorial

z, w = sp.symbols('z w')
# 1. Residue of f(z)/(z-w)^{n+1} at z=w equals f^{(n)}(w)/n! (symbolic, several f, n).
ok = True
for f in [sp.exp(z), sp.sin(3*z)*z**2, 1/(2-z), sp.cos(z)*sp.exp(2*z)]:
    for n in range(0, 5):
        w0 = sp.Rational(1, 3)
        res = sp.residue(f/(z - w0)**(n+1), z, w0)
        target = sp.diff(f, z, n).subs(z, w0)/factorial(n)
        ok &= sp.simplify(res - target) == 0
print("Res_{z=w} f/(z-w)^{n+1} = f^(n)(w)/n! for 4 functions, n=0..4:", ok)

# 2. Numerical Cauchy derivative formula on |z-a|=r, a=0.2+0.1i, r=0.7, w=0.5-0.2i, f=1/(2-z) (R=1.8).
a, r, wn = 0.2+0.1j, 0.7, 0.5-0.2j
N = 4000
t = np.linspace(0, 2*np.pi, N, endpoint=False)
zz = a + r*np.exp(1j*t); dz = 1j*r*np.exp(1j*t)*(2*np.pi/N)
fn = lambda x: 1/(2-x)
for n in range(5):
    I = factorial(n)/(2j*np.pi)*np.sum(fn(zz)/(zz-wn)**(n+1)*dz)
    exact = factorial(n)/(2-wn)**(n+1)
    print(f"n={n}: contour {I:.12f}, exact {exact:.12f}, |diff|={abs(I-exact):.1e}")
# winding number of |z-a|=r about w
print("winding about w:", np.round((np.sum(dz/(zz-wn))/(2j*np.pi)).real, 10))

# 3. Derivative estimate: sup_{|z-z0|<=rho}|h^{(n)}| <= n! 2 rho^{-n} sup_{|z-z0|=2 rho}|h|.
z0, rho = 0.1, 0.3
h = lambda x: np.exp(3*x)
circ = z0 + 2*rho*np.exp(1j*t)
M = np.abs(h(circ)).max()
disc = z0 + rho*np.sqrt(np.random.default_rng(0).random(5000))*np.exp(2j*np.pi*np.random.default_rng(1).random(5000))
for n in range(5):
    lhs = np.abs(3**n*h(disc)).max()
    print(f"n={n}: sup|h^(n)| on small disc {lhs:.4f} <= bound {factorial(n)*2*rho**(-n)*M:.4f}:",
          lhs <= factorial(n)*2*rho**(-n)*M)

# 4. Hurwitz example on D(0,1): g = z^2 (m=2 at a=0), g_k = z^2 - 1/k^2 + z^3/k, eps=0.25.
def count(fun, dfun, c, rad, N=20000):
    tt = np.linspace(0, 2*np.pi, N, endpoint=False)
    zc = c + rad*np.exp(1j*tt); d = 1j*rad*np.exp(1j*tt)*(2*np.pi/N)
    return np.sum(dfun(zc)/fun(zc)*d)/(2j*np.pi)
eps = 0.25
for k in [2, 4, 5, 8, 20, 100]:
    roots = np.roots([1/k, 1, 0, -1/k**2])
    inside = int(np.sum(np.abs(roots) < eps))
    ap = count(lambda x: x**2 - 1/k**2 + x**3/k, lambda x: 2*x + 3*x**2/k, 0, eps/2)
    print(f"k={k}: zeros in D(0,{eps}) = {inside}; argument-principle count on |z|=eps/2: {ap.real:.6f}")
