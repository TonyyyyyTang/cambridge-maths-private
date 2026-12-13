"""Audit check for IB/2024/P4/q3F (Claude Opus 5.5 fresh auditor)."""
import numpy as np
import sympy as sp
from scipy.integrate import quad

def f(z):
    re = quad(lambda t: (np.exp(t*z)/(1+t*t)).real, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
    im = quad(lambda t: (np.exp(t*z)/(1+t*t)).imag, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
    return re + 1j*im

def fprime(z):
    re = quad(lambda t: (t*np.exp(t*z)/(1+t*t)).real, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
    im = quad(lambda t: (t*np.exp(t*z)/(1+t*t)).imag, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
    return re + 1j*im

# f(0) = pi/4 exactly
print("f(0) =", f(0), " pi/4 =", np.pi/4)
assert abs(f(0) - np.pi/4) < 1e-12

# Cauchy-Riemann / complex differentiability: difference quotients in several
# directions agree with the differentiated integral
for z0 in (0.3+0.7j, -2+1j, 1.5-3j):
    h = 1e-6
    qs = [(f(z0 + h*d) - f(z0 - h*d))/(2*h*d) for d in (1, 1j, np.exp(0.7j))]
    print("z0", z0, "quotients", [complex(round(q.real, 7), round(q.imag, 7)) for q in qs],
          "integral", complex(round(fprime(z0).real, 7), round(fprime(z0).imag, 7)))
    assert all(abs(q - fprime(z0)) < 1e-6 for q in qs)

# integral of f around a triangle is zero
def seg_int(a, b, n=20):
    xs, ws = np.polynomial.legendre.leggauss(n)
    s = 0
    for x, w in zip(xs, ws):
        u = (x + 1)/2
        s += w/2 * f(a + u*(b - a))*(b - a)
    return s
T = [0, 2+1j, -1+3j]
tri = sum(seg_int(T[k], T[(k+1) % 3]) for k in range(3))
print("triangle integral of f:", abs(tri))
assert abs(tri) < 1e-10

# Lipschitz bound used for continuity: |f(z)-f(w)| <= e^R |z-w| on |z|,|w|<=R
R = 2.0
rng = np.random.default_rng(0)
for _ in range(20):
    a = R*np.sqrt(rng.random())*np.exp(2j*np.pi*rng.random())
    b = R*np.sqrt(rng.random())*np.exp(2j*np.pi*rng.random())
    assert abs(f(a) - f(b)) <= np.exp(R)*abs(a - b) + 1e-12
print("Lipschitz bound e^R|z-w| holds on samples (R=2)")

# Counterexample: integral of 1/z around unit circle = 2 pi i (exact, sympy)
th = sp.symbols('theta', real=True)
zz = sp.exp(sp.I*th)
I = sp.integrate(sp.simplify(1/zz*sp.diff(zz, th)), (th, 0, 2*sp.pi))
print("oint dz/z =", I)
assert sp.simplify(I - 2*sp.pi*sp.I) == 0
print("ALL CHECKS PASSED")
