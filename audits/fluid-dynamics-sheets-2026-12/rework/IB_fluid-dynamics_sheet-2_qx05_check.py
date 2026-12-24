"""Blind audit check: start-up of plane Couette flow (sheet 2, original question 5)."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

y, t = sp.symbols('y t', positive=True)
U, h, nu, mu = sp.symbols('U h nu mu', positive=True)
n = sp.symbols('n', integer=True, positive=True)

uinf = U*(1 - y/h)
assert sp.diff(uinf, y, 2) == 0 and uinf.subs(y, 0) == U and uinf.subs(y, h) == 0
print('steady flow: ok')

bn = sp.simplify(2/h*sp.integrate(uinf*sp.sin(n*sp.pi*y/h), (y, 0, h)))
assert sp.simplify(bn - 2*U/(n*sp.pi)) == 0
print('Fourier coefficient b_n =', bn)

mode = 2*U/(n*sp.pi)*sp.sin(n*sp.pi*y/h)*sp.exp(-n**2*sp.pi**2*nu*t/h**2)
assert sp.simplify(sp.diff(mode, t) - nu*sp.diff(mode, y, 2)) == 0
assert mode.subs(y, 0) == 0 and sp.simplify(mode.subs(y, h)) == 0
stress = sp.simplify(mu*sp.diff(-mode, y).subs(y, 0))
assert sp.simplify(stress + 2*mu*U/h*sp.exp(-n**2*sp.pi**2*nu*t/h**2)) == 0
print('each mode solves the problem; its stress contribution =', stress)

# Independent numerical solution (U = h = nu = 1): method of lines, compared with the series.
N = 400
Y = np.linspace(0, 1, N+1); d = Y[1]
def rhs(_, w):
    f = np.concatenate(([1.0], w, [0.0]))
    return (f[2:] - 2*f[1:-1] + f[:-2])/d**2
times = [0.01, 0.05, 0.2, 1.0]
import scipy.sparse as ss
J = ss.diags([1, -2, 1], [-1, 0, 1], shape=(N-1, N-1), format='csc')/d**2
s = solve_ivp(rhs, (0, 1), np.zeros(N-1), method='BDF', t_eval=times, rtol=1e-8, atol=1e-10, jac=J)
k = np.arange(1, 400)
for i, T in enumerate(times):
    ser = 1 - Y - (2/(np.pi*k)*np.exp(-k**2*np.pi**2*T) * np.sin(np.pi*np.outer(Y, k))).sum(axis=1)
    num = np.concatenate(([1.0], s.y[:, i], [0.0]))
    err = abs(ser - num).max()
    g_num = (-3*num[0] + 4*num[1] - num[2])/(2*d)
    g_ser = -(1 + 2*np.exp(-k**2*np.pi**2*T).sum())
    print(f't={T}: max|series-PDE|={err:.1e}, wall stress series {g_ser:.6f}, PDE {g_num:.6f}')
    assert err < 1e-4 and abs(g_num - g_ser) < 1e-3*abs(g_ser)

# Divergence at t -> 0+: compare with the impulsive-plate law -1/sqrt(pi t).
for T in (1e-2, 1e-4, 1e-6):
    kk = np.arange(1, int(20/np.sqrt(T)))
    S = 1 + 2*np.exp(-kk**2*np.pi**2*T).sum()
    print(f't={T:g}: |stress| = {S:.6f}, 1/sqrt(pi t) = {1/np.sqrt(np.pi*T):.6f}')
    assert abs(S*np.sqrt(np.pi*T) - 1) < 1e-6
S = 1 + 2*np.exp(-k**2*np.pi**2*3.0).sum()
assert abs(S - 1) < 1e-10
print('t=3: |stress| - 1 =', S-1)
print('ALL CHECKS PASSED')
