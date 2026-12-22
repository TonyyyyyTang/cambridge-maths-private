"""Blind audit check: 1D bound states are non-degenerate, can be made real, <p>=0."""
import numpy as np, sympy as sp
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp

# 1. Wronskian identity from the TISE (hbar=2m=1: chi'' = (U-E) chi), any U
x, E = sp.symbols('x E'); U, a, b = (sp.Function(n)(x) for n in ('U', 'a', 'b'))
dW = sp.diff(a*b.diff(x) - b*a.diff(x), x)
assert sp.simplify(dW.subs({a.diff(x, 2): (U-E)*a, b.diff(x, 2): (U-E)*b})) == 0

# 2. Exact example: U=-6 sech^2 x has chi=tanh x sech x (with a zero at 0), E=-1
c = sp.tanh(x)*sp.sech(x)
assert sp.simplify((-c.diff(x, 2) - 6*sp.sech(x)**2*c + c).rewrite(sp.exp)) == 0
assert sp.simplify(c*c.diff(x) - (c**2/2).diff(x)) == 0       # integrand of <p> is a total derivative
assert sp.limit(c**2, x, sp.oo) == 0 and sp.limit(c**2, x, -sp.oo) == 0

# 3. Asymmetric rapidly decaying double well: levels simple, <p>=0 for complex phase
L, N = 14.0, 5601
X = np.linspace(-L, L, N); h = X[1]-X[0]
Uf = lambda s: -7*np.exp(-(s+2)**2) - 6.2*np.exp(-1.3*(s-2)**2) - 1.5*np.exp(-(s-.3)**2)
w, V = eigh_tridiagonal(2/h**2 + Uf(X), -np.ones(N-1)/h**2, select='v', select_range=(-20, -1e-3))
assert len(w) >= 2 and np.min(np.diff(w)) > 1e-3
for k in range(len(w)):
    f = V[:, k]/np.sqrt(h)*np.exp(0.7j)            # normalised, complex phase
    p = np.sum(np.conj(f)*(-1j)*np.gradient(f, h))*h
    assert abs(p) < 1e-9
    # reality recipe: conj f = c f, |c|=1, multiply by sqrt(c)
    j = np.argmax(abs(f)); cc = np.conj(f[j])/f[j]
    assert abs(abs(cc)-1) < 1e-12 and np.max(abs(np.conj(f)-cc*f)) < 1e-9
    assert np.max(abs((np.sqrt(cc)*f).imag)) < 1e-9

# 4. At E<0 the solution space has exactly one direction decaying at +infinity:
#    the Wronskian of two general solutions is a non-zero constant (so not both decay)
E0 = w[0]
s = solve_ivp(lambda t, y: [y[1], (Uf(t)-E0)*y[0], y[3], (Uf(t)-E0)*y[2]], (0, 5),
              [1, 0, 0, 1], rtol=1e-11, atol=1e-13)
Ws = s.y[0]*s.y[3]-s.y[2]*s.y[1]
assert np.max(abs(Ws-1)) < 1e-5

# 5. Contrast: a non-eigenstate (superposition with relative phase) can have <p> != 0
g = (V[:, 0]+1j*V[:, 1])/np.sqrt(2*h)
assert abs(np.sum(np.conj(g)*(-1j)*np.gradient(g, h))*h) > 1e-4
print('levels', w)
print('PASS q11: Wronskian constant, levels simple, eigenfunctions real up to phase, <p>=0')
