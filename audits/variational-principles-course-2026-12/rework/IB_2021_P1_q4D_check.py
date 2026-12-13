"""Blind audit check for IB/2021/P1/q4D (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from sympy.calculus.euler import euler_equations

x, y, lam, h, a, b = sp.symbols('x y lambda h a b', positive=True)
u = sp.Function('u')(x, y)

# 1. EL of augmented functional |grad u|^2 - lam u^2
F = u.diff(x)**2 + u.diff(y)**2 - lam*u**2
eq = euler_equations(F, u, [x, y])[0]
print("EL = -2(Lap u + lam u):",
      sp.simplify(eq.lhs + 2*(u.diff(x, 2) + u.diff(y, 2) + lam*u)) == 0)

# 2. Identity div(u grad u) = |grad u|^2 + u Lap u
lhs = (u*u.diff(x)).diff(x) + (u*u.diff(y)).diff(y)
rhs = u.diff(x)**2 + u.diff(y)**2 + u*(u.diff(x, 2) + u.diff(y, 2))
print("div(u grad u) identity:", sp.simplify(lhs - rhs) == 0)

# 3. Rectangle [0,a]x[0,b]: normalised eigenfunctions, I[u] = lambda
for m, n in [(1, 1), (2, 1), (1, 3)]:
    U = 2/sp.sqrt(a*b)*sp.sin(m*sp.pi*x/a)*sp.sin(n*sp.pi*y/b)
    norm = sp.simplify(sp.integrate(U**2, (x, 0, a), (y, 0, b)))
    L = sp.simplify(-(U.diff(x, 2) + U.diff(y, 2))/U)
    I = sp.simplify(sp.integrate(U.diff(x)**2 + U.diff(y)**2, (x, 0, a), (y, 0, b)))
    print(f"(m,n)=({m},{n}): norm={norm}, lambda={L}, I={I}, I-lambda={sp.simplify(I-L)}")

# 4. Constrained first variation: perturb U along eta, renormalise; dI/dh = 0 at eigenfunction
U = 2*sp.sin(sp.pi*x)*sp.sin(sp.pi*y)        # unit square, lambda = 2 pi^2
eta = x*(1-x)*y*(1-y)*(1+x)                   # vanishes on boundary
w = U + h*eta
N = sp.integrate(w**2, (x, 0, 1), (y, 0, 1))
Iw = sp.integrate(w.diff(x)**2 + w.diff(y)**2, (x, 0, 1), (y, 0, 1))
R = Iw/N
print("d/dh [I/N] at h=0 (eigenfunction):", sp.simplify(sp.diff(R, h).subs(h, 0)))
# a normalised non-eigenfunction is not stationary
V = x*(1-x)*y*(1-y); V = V/sp.sqrt(sp.integrate(V**2, (x, 0, 1), (y, 0, 1)))
eta2 = x**3*(1-x)*y*(1-y)   # symmetric part not proportional to V
w = V + h*eta2
R = sp.integrate(w.diff(x)**2 + w.diff(y)**2, (x, 0, 1), (y, 0, 1))/sp.integrate(w**2, (x, 0, 1), (y, 0, 1))
dv = sp.simplify(sp.diff(R, h).subs(h, 0))
print("d/dh [I/N] at h=0 (non-eigenfunction):", dv, "=", sp.N(dv))
