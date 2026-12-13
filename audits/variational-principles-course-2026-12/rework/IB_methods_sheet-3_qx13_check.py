"""Blind audit check for IB/methods/sheet-3/qx13 (Claude Opus 5.5 fresh auditor).
Checks: (1) symbolic first variation of F - lam*G gives the SL equation;
(2) for a non-trivial regular SL problem, eigenvalues from shooting equal the Rayleigh
quotient of the eigenfunction; (3) Ritz minimum of Q >= lambda_0 and converges to it;
(4) Q[y_k + eps*eta] - lambda_k = eps^2 (F[eta]-lambda_k G[eta]) / G[y_k+eps*eta] exactly,
with both signs for k = 1 (saddle) and only positive for k = 0; (5) classic trial function."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.linalg import eigh
from sympy.calculus.euler import euler_equations

x, lam = sp.symbols('x lambda')
y = sp.Function('y'); p = sp.Function('p'); q = sp.Function('q'); w = sp.Function('w')
L = p(x)*y(x).diff(x)**2 + q(x)*y(x)**2 - lam*w(x)*y(x)**2
eq = euler_equations(L, y(x), x)[0]
target = -2*((p(x)*y(x).diff(x)).diff(x) - q(x)*y(x) + lam*w(x)*y(x))
print("(1) EL of p y'^2 + q y^2 - lam w y^2 minus -2[(py')'-qy+lam w y]:", sp.simplify(eq.lhs - target))

# (5) -y'' = lam y on [0,pi], Dirichlet; trial x(pi-x)
X = sp.symbols('X')
tr = X*(sp.pi - X)
Qtr = sp.integrate(tr.diff(X)**2, (X, 0, sp.pi))/sp.integrate(tr**2, (X, 0, sp.pi))
print("(5) Q[x(pi-x)] =", sp.simplify(Qtr), "=", float(Qtr), ">= lambda_0 = 1")

# (2) p=1+x, q=x, w=1+x^2 on [0,1], y(0)=y(1)=0
P = lambda s: 1+s; Pp = lambda s: 1.0; Qf = lambda s: s; W = lambda s: 1+s*s
def shoot(l, dense=False):
    # u = y, v = p y'
    f = lambda s, z: [z[1]/P(s), (Qf(s) - l*W(s))*z[0]]
    return solve_ivp(f, [0, 1], [0.0, 1.0], rtol=1e-12, atol=1e-13, dense_output=dense)
def end(l): return shoot(l).y[0, -1]
grid = np.linspace(0.5, 400, 800); vals = [end(l) for l in grid]
eigs = [brentq(end, grid[i], grid[i+1], xtol=1e-13) for i in range(len(grid)-1) if vals[i]*vals[i+1] < 0][:4]
print("(2) shooting eigenvalues:", eigs)
def efun(l):
    sol = shoot(l, True)
    yy = lambda s: sol.sol(s)[0]; yp = lambda s: sol.sol(s)[1]/P(s)
    return yy, yp
def FG(f, fp):
    F = quad(lambda s: P(s)*fp(s)**2 + Qf(s)*f(s)**2, 0, 1, limit=200, epsabs=1e-13)[0]
    G = quad(lambda s: W(s)*f(s)**2, 0, 1, limit=200, epsabs=1e-13)[0]
    return F, G
for l in eigs:
    f, fp = efun(l); F, G = FG(f, fp)
    print(f"    lambda = {l:.10f}, Q[y] = {F/G:.10f}, diff = {F/G-l:.2e}")
    assert abs(F/G - l) < 1e-7*max(1, l)

# (3) Ritz with sine basis: generalized eigenproblem A c = mu B c
def ritz(N):
    A = np.zeros((N, N)); B = np.zeros((N, N))
    for i in range(1, N+1):
        for j in range(i, N+1):
            fi = lambda s: np.sin(i*np.pi*s); fj = lambda s: np.sin(j*np.pi*s)
            dfi = lambda s: i*np.pi*np.cos(i*np.pi*s); dfj = lambda s: j*np.pi*np.cos(j*np.pi*s)
            A[i-1, j-1] = A[j-1, i-1] = quad(lambda s: P(s)*dfi(s)*dfj(s) + Qf(s)*fi(s)*fj(s), 0, 1, limit=200)[0]
            B[i-1, j-1] = B[j-1, i-1] = quad(lambda s: W(s)*fi(s)*fj(s), 0, 1, limit=200)[0]
    return eigh(A, B, eigvals_only=True)
for N in [1, 2, 4, 8, 12]:
    mu = ritz(N)
    print(f"(3) Ritz N={N:2d}: min Q over span = {mu[0]:.10f} (>= lambda_0? {mu[0] >= eigs[0]-1e-9})")

# (4) exact second-variation identity and saddle signs
y0, y0p = efun(eigs[0]); y1, y1p = efun(eigs[1]); y2, y2p = efun(eigs[2])
def Qof(f, fp):
    F, G = FG(f, fp); return F/G
for (k, yk, ykp) in [(0, y0, y0p), (1, y1, y1p)]:
    lk = eigs[k]
    for name, eta, etap in [("y0", y0, y0p), ("y2", y2, y2p), ("x(1-x)", lambda s: s*(1-s), lambda s: 1-2*s)]:
        eps = 0.05
        f = lambda s: yk(s) + eps*eta(s); fp = lambda s: ykp(s) + eps*etap(s)
        lhs = Qof(f, fp) - lk
        Fe, Ge = FG(eta, etap); _, Gf = FG(f, fp)
        rhs = eps**2*(Fe - lk*Ge)/Gf
        print(f"(4) k={k}, eta={name:7s}: Q-lambda_k = {lhs:+.6e}, formula = {rhs:+.6e}")
        assert abs(lhs - rhs) < 1e-8
