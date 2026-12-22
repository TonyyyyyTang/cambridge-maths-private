"""qx01: s-wave states of the spherical square well. Units hbar=1, 2m=1, a=1, so U0 = xi0^2."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
pi = np.pi
def roots(x0):
    out = []; n = 0
    while (n+.5)*pi < x0:
        lo, hi = (n+.5)*pi, min((n+1)*pi, x0)
        F = lambda x: x*np.cos(x) + np.sqrt(max(x0**2-x*x, 0))*np.sin(x)   # xi cot xi = -eta
        out.append(brentq(F, lo+1e-13, hi-(1e-13 if hi < x0 else 0))); n += 1
    return out
L, N = 40., 40000; h = L/N; r = h*np.arange(1, N)
for x0 in (1.0, 1.5, 2.0, 4.0, 5.5, 9.0):
    xs = roots(x0)
    assert len(xs) == max(0, int(np.ceil(x0/pi-.5)))
    U = np.where(r < 1-h/4, -x0**2, 0.); U[np.isclose(r, 1)] = -x0**2/2
    ev = eigh_tridiagonal(2/h**2+U, -np.ones(N-2)/h**2, select='v', select_range=(-x0**2-1, -1e-6))[0]
    assert len(ev) == len(xs), (x0, ev, xs)
    for x, e in zip(xs, ev):
        E = x*x-x0**2; assert abs(E-e) < 2e-3*max(1, abs(E)), (x0, E, e)
        k, ka = x, np.sqrt(-E); A = np.sqrt(ka/(2*pi*(1+ka))); B = A*np.sin(k)*np.exp(ka)
        assert np.isclose(k*np.cos(k)*A, -ka*B*np.exp(-ka))
        nrm = 4*pi*(quad(lambda s: (A*np.sin(k*s))**2, 0, 1)[0] + quad(lambda s: (B*np.exp(-ka*s))**2, 1, np.inf)[0])
        assert np.isclose(nrm, 1)
# monotonicity of -xi cot xi and the inequality int u'^2 >= (pi/2)^2 int u^2 on [0,1], u(0)=0
t = np.linspace(.01, 30, 100000); assert np.all(t-np.sin(t)*np.cos(t) > 0)
M = 2000; hh = 1/M; d = np.full(M, 2/hh**2); d[-1] = 1/hh**2
low = eigh_tridiagonal(d, -np.ones(M-1)/hh**2, select='i', select_range=(0, 0))[0][0]
assert abs(low-(pi/2)**2) < 5e-3
print("threshold xi0 = pi/2; number of s states = ceil(xi0/pi - 1/2) checked against finite differences; norm OK")
print("PASS qx01")
