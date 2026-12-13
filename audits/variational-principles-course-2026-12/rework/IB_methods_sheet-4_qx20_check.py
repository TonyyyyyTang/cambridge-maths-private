"""Blind audit check for IB/methods/sheet-4/qx20 (Fermat's principle, c = c0/(1-ky)^(1/2)).
Claude Opus 5.5 fresh auditor subagent, 2026-12-13."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize

x, k, A, y0, B, C = sp.symbols('x k A y0 B C', real=True)
y = sp.Function('y')
p = sp.Symbol('p')
Y = sp.Symbol('Y')

F = sp.sqrt(1 - k*Y) * sp.sqrt(1 + p**2)
Fx = F.subs({Y: y(x), p: y(x).diff(x)})
EL = sp.diff(F, Y).subs({Y: y(x), p: y(x).diff(x)}) - sp.diff(sp.diff(F, p).subs({Y: y(x), p: y(x).diff(x)}), x)
ypp = sp.solve(sp.Eq(EL, 0), y(x).diff(x, 2))[0]
target = -k*(1 + y(x).diff(x)**2)/(2*(1 - k*y(x)))
print("1. E-L gives y'' = -k(1+y'^2)/(2(1-ky)):", sp.simplify(ypp - target) == 0)

# first integral F - y' F_p is proportional to sqrt((1-ky)/(1+y'^2)); its square is conserved
H = sp.simplify((F - p*sp.diff(F, p)))
print("2. F - y'F_y' =", H)
Q = ((1 - k*y(x))/(1 + y(x).diff(x)**2))
dQ = sp.diff(Q, x).subs(y(x).diff(x, 2), target)
print("   d/dx[(1-ky)/(1+y'^2)] on E-L solutions:", sp.simplify(dQ))

# parabola y = C + Bx - k x^2/(4A^2) with A^2 = (1-ky)/(1+y'^2) solves the E-L equation
par = C + B*x - k*x**2/(4*A**2)
res = (1 - k*par)/(1 + sp.diff(par, x)**2)
# choose C so that the first integral equals A^2: (1-kC) - kBx + k^2x^2/(4A^2) = A^2(1 + B^2 - kBx/A^2 + k^2x^2/(4A^4))
print("3. parabola y = C + Bx - k x^2/(4A^2):")
Csol = sp.solve(sp.Eq(sp.expand(res*(1 + sp.diff(par, x)**2)).subs(x, 0), A**2*(1 + B**2)), C)[0]
parC = par.subs(C, Csol)
ELpar = sp.simplify(sp.diff(parC, x, 2) - target.subs({y(x).diff(x): sp.diff(parC, x), y(x): parC}))
print("   C =", Csol, "; E-L residual on parabola:", ELpar)

# symmetric ray through (+-x0, 0) with apex y0
x0s = sp.Symbol('x0', positive=True)
ray = y0 - k*x**2/(4*(1 - k*y0))
ELray = sp.simplify(sp.diff(ray, x, 2) - target.subs({y(x).diff(x): sp.diff(ray, x), y(x): ray}))
print("4. E-L residual on y = y0 - k x^2/(4(1-ky0)):", ELray)
rel = sp.solve(sp.Eq(ray.subs(x, x0s), 0), x0s)
print("   x0 with y(x0)=0:", rel, "-> (k x0)^2 - 4ky0(1-ky0) =",
      [sp.simplify((k*r)**2 - 4*k*y0*(1 - k*y0)) for r in rel])

# 5. numerical shooting: integrate the full E-L ODE from (-x0,0) and match (x0,0)
kv, x0v = 0.7, 0.6
def shoot(s):
    sol = solve_ivp(lambda t, u: [u[1], -kv*(1 + u[1]**2)/(2*(1 - kv*u[0]))],
                    [-x0v, x0v], [0.0, s], rtol=1e-12, atol=1e-13, dense_output=True)
    return sol
s = brentq(lambda s: shoot(s).y[0, -1], 0.01, 2.0)   # low ray
s_hi = brentq(lambda s: shoot(s).y[0, -1], 2.0, 50.0) if shoot(2.0).y[0, -1] * shoot(50.0).y[0, -1] < 0 else None
sol = shoot(s)
xs = np.linspace(-x0v, x0v, 20001)
ymax = sol.sol(xs)[0].max()
roots = [r for r in np.roots([kv**2, -kv, (kv*x0v)**2/4]) if abs(r.imag) < 1e-14]
print(f"5. shooting k={kv}, x0={x0v}: numerical y0 = {ymax:.10f}; roots of ky0(1-ky0)=(kx0)^2/4 give y0 =",
      sorted(f"{r.real:.10f}" for r in roots), "(both < 1/k =", f"{1/kv:.6f})")
yp = y0 - k*x**2/(4*(1 - k*y0))
err = max(abs(sol.sol(t)[0] - float(yp.subs({y0: ymax, k: kv, x: t}))) for t in np.linspace(-x0v, x0v, 41))
print(f"   max |numerical ray - parabola| = {err:.2e}")
if s_hi is not None:
    sh = shoot(s_hi); print(f"   second (high) ray: numerical y0 = {sh.sol(xs)[0].max():.10f}")

# 6. Fermat minimum check: travel time (times c0) of the parabola vs perturbed paths
def T(fun, dfun):
    return quad(lambda t: np.sqrt(1 - kv*fun(t))*np.sqrt(1 + dfun(t)**2), -x0v, x0v, epsabs=1e-13)[0]
y0n = ymax
f0 = lambda t: y0n - kv*t**2/(4*(1 - kv*y0n)); d0 = lambda t: -kv*t/(2*(1 - kv*y0n))
T0 = T(f0, d0)
worst = min(T(lambda t, e=e, m=m: f0(t) + e*np.sin(m*np.pi*(t + x0v)/(2*x0v)),
              lambda t, e=e, m=m: d0(t) + e*m*np.pi/(2*x0v)*np.cos(m*np.pi*(t + x0v)/(2*x0v))) - T0
            for e in (-0.02, 0.02) for m in (1, 2, 3))
print(f"6. min over perturbations of T(perturbed) - T(parabola) = {worst:.3e} (>0 means parabola is shorter)")
