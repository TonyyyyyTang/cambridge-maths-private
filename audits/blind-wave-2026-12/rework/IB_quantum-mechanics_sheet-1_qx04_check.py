import numpy as np, sympy as sp
from scipy.linalg import eigh_tridiagonal
x = sp.symbols('x', real=True); f = sp.Function('f')(x)
A = lambda u: sp.diff(u, x)+sp.tanh(x)*u
Ad = lambda u: -sp.diff(u, x)+sp.tanh(x)*u
d = sp.simplify(sp.expand(Ad(A(f)))-(-f.diff(x, 2)-2*(1-sp.tanh(x)**2)*f+f))
assert d == 0; print("A+A = -d^2 - 2 sech^2 + 1: OK")
p = 1/(sp.sqrt(2)*sp.cosh(x))
assert sp.simplify(A(p).rewrite(sp.exp)) == 0
import mpmath as mp
n = mp.quad(lambda t: mp.sech(t)**2/2, [-mp.inf, 0, mp.inf]); assert abs(n-1) < 1e-12
print("A psi0 = 0, norm =", n)
N, L = 8001, 20.0
xs = np.linspace(-L, L, N); h = xs[1]-xs[0]
w, v = eigh_tridiagonal(2/h**2-2/np.cosh(xs)**2, -np.ones(N-1)/h**2, select='i', select_range=(0, 2))
psi = np.abs(v[:, 0])/np.sqrt(h)
print("lowest numerical curly-E:", w, " max |psi-psi0| =", abs(psi-1/(np.sqrt(2)*np.cosh(xs))).max())
assert abs(w[0]+1) < 1e-4 and w[1] > 0 and abs(psi-1/(np.sqrt(2)*np.cosh(xs))).max() < 1e-4
# integration by parts on a complex non-eigen wavefunction
g = lambda t: (1+1j*t)*mp.exp(-t*t/2+0.3j*t)
Ag = lambda t: mp.diff(g, t)+mp.tanh(t)*g(t)
AdA = lambda t: -mp.diff(g, t, 2)+(1-2*mp.sech(t)**2)*g(t)
l = mp.quad(lambda t: mp.conj(g(t))*AdA(t), [-9, 0, 9]); r = mp.quad(lambda t: abs(Ag(t))**2, [-9, 0, 9])
print("by parts:", mp.nstr(l, 10), mp.nstr(r, 10)); assert abs(l-r) < 1e-8
print("OK")
