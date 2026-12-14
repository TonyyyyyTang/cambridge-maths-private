"""Blind audit check for IB/2003/P3/q2D (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
import numpy as np
from scipy.optimize import minimize

th, al, k, th0 = sp.symbols('theta alpha k theta0', positive=True)
r = sp.Function('r')(th)
s = sp.sin(al)

# 1. Metric: cone z = r cot(alpha), (x,y,z) = (r cos th, r sin th, r cot al)
X = sp.Matrix([r*sp.cos(th), r*sp.sin(th), r*sp.cot(al)])
ds2 = sp.simplify(sum(c**2 for c in X.diff(th)))
target = r**2 + r.diff(th)**2/sp.sin(al)**2
print("1. |dX/dtheta|^2 - (r^2 + r'^2 cosec^2 a) =", sp.simplify(ds2 - target))

# 2. Euler-Lagrange for L = sqrt(r^2 + c^2 r'^2), check r = k sec(s(th-th0))
R, Rp = sp.symbols('R Rp', positive=True)
c = 1/s
L = sp.sqrt(R**2 + c**2*Rp**2)
rsol = k/sp.cos(s*(th - th0))
sub = {R: rsol, Rp: rsol.diff(th)}
EL = sp.diff(L.diff(Rp).subs(sub), th) - L.diff(R).subs(sub)
print("2. EL residual for r = k sec(sin a (th-th0)):", sp.simplify(EL))
H = (L - Rp*L.diff(Rp)).subs(sub)
print("   first integral r^2/L along solution:", sp.simplify(H))
u = 1/rsol
print("   u=1/r satisfies u''+sin^2(a) u = 0:", sp.simplify(u.diff(th, 2) + s**2*u))

# 3. Numerical: compare length of the analytic curve with a direct discretised minimisation
def length(rvals, thvals, a):
    X = np.stack([rvals*np.cos(thvals), rvals*np.sin(thvals), rvals/np.tan(a)], 1)
    return np.sum(np.linalg.norm(np.diff(X, axis=0), axis=1))

rng = np.random.default_rng(1)
for trial in range(4):
    a = rng.uniform(0.2, 1.3)
    r1, r2 = rng.uniform(0.5, 3, 2)
    th1, th2 = 0.0, rng.uniform(0.3, np.pi)
    sa = np.sin(a)
    # solve 1/r = A cos(s th) + B sin(s th)
    M = np.array([[np.cos(sa*th1), np.sin(sa*th1)], [np.cos(sa*th2), np.sin(sa*th2)]])
    A, B = np.linalg.solve(M, [1/r1, 1/r2])
    N = 400
    T = np.linspace(th1, th2, N)
    ra = 1/(A*np.cos(sa*T) + B*np.sin(sa*T))
    La = length(ra, T, a)
    # development chord: radii rho=r/s, angle difference s*dtheta
    chord = np.sqrt((r1/sa)**2 + (r2/sa)**2 - 2*(r1/sa)*(r2/sa)*np.cos(sa*(th2 - th1)))
    # direct minimisation over interior r values
    n = 60
    Tn = np.linspace(th1, th2, n)
    f = lambda q: length(np.concatenate([[r1], q, [r2]]), Tn, a)
    q0 = np.linspace(r1, r2, n)[1:-1] * 1.3
    res = minimize(f, q0, method='L-BFGS-B', bounds=[(1e-3, None)]*(n - 2))
    print(f"3. alpha={a:.3f} r1={r1:.3f} r2={r2:.3f} dth={th2:.3f}: analytic={La:.6f} "
          f"development chord={chord:.6f} direct min (n={n})={res.fun:.6f} "
          f"max|r_num - r_analytic|={np.max(np.abs(res.x - 1/(A*np.cos(sa*Tn[1:-1]) + B*np.sin(sa*Tn[1:-1])))):.2e}")
