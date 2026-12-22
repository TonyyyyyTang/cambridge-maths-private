"""Blind audit check: IB 2016 P1 q18D (multistep order and convergence)."""
from sympy import symbols, solve, Rational as F, simplify, exp, series, expand, roots, factor
import numpy as np

th, a, s0, s1, s2, h, w = symbols('theta a s0 s1 s2 h w')
rho = [a, th, 1]; sig = [s0, s1, s2]


def cond(k):
    L = sum(l**k*rho[l] for l in range(3))
    return L - (k*sum(l**(k-1)*sig[l] for l in range(3)) if k else 0)


sol = solve([cond(k) for k in range(4)], [a, s0, s1, s2], dict=True)
assert len(sol) == 1
sol = sol[0]
want = {a: -1-th, s0: F(1, 3)+5*th/12, s1: F(4, 3)+2*th/3, s2: F(1, 3)-th/12}
for k in want:
    assert simplify(sol[k]-want[k]) == 0
# k=4 condition holds only for theta = 0
assert solve(cond(4).subs(want), th) == [0]
# defect for y = e^t starts at h^4 (h^5 when theta = 0)
D = sum(rho[l]*exp(l*h) for l in range(3)) - h*sum(sig[l]*exp(l*h) for l in range(3))
D = expand(series(D.subs(want), h, 0, 6).removeO())
assert all(simplify(D.coeff(h, k)) == 0 for k in range(4))
assert simplify(D.coeff(h, 4) - th/24) == 0
assert simplify(D.coeff(h, 5).subs(th, 0)) != 0
assert simplify(w**2+th*w-1-th - (w-1)*(w+1+th)) == 0


def err(theta, N):
    """y'=-y on [0,1]; second starting value perturbed by h^4."""
    H = 1.0/N
    A = -1-theta; S = [1/3+5*theta/12, 4/3+2*theta/3, 1/3-theta/12]
    y = [1.0, np.exp(-H)+H**4]
    for n in range(N-1):
        y.append((-theta*y[-1]-A*y[-2]-H*(S[0]*y[-2]+S[1]*y[-1]))/(1+H*S[2]))
    return max(abs(y[n]-np.exp(-n*H)) for n in range(N+1))


for theta in (-1.9, -1.5, -1.0, -0.5, -0.1, 0.0):
    e = [err(theta, N) for N in (400, 800)]
    assert 2.7 < np.log2(e[0]/e[1]) < 4.3, (theta, e)
for theta in (-2.2, 0.1, 1.0):
    assert err(theta, 800) > 1e3*err(theta, 100) and err(theta, 800) > 1, theta


def growth(theta, N):
    """rho recurrence alone (y'=0), exact y=0, starting error 1/N -> 0."""
    y = [0.0, 1.0/N]
    for n in range(N-1):
        y.append(-theta*y[-1]+(1+theta)*y[-2])
    return max(map(abs, y))


assert abs(growth(-2.0, 1000)-1) < 1e-9          # does not tend to 0
assert growth(0.0, 1000) <= 1e-3+1e-15           # simple root -1 is harmless
print("PASS: IB 2016 P1 q18D coefficients, order and range -2 < theta <= 0 verified")
