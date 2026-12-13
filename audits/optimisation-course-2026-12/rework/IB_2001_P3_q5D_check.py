"""Blind audit check for IB/2001/P3/q5D (Claude Opus 5.5 fresh auditor)."""
import random
import sympy as sp
from fractions import Fraction as F

# symbolic for n = 4
n = 4
a = sp.symbols('a1:%d' % (n+1)); xs = sp.symbols('x1:%d' % (n+1)); lam, mu = sp.symbols('lam mu')
S1 = sum(a); S2 = sum(t**2 for t in a); D = n*S2 - S1**2
L = sum(t**2 for t in xs) - lam*(sum(xs) - 1) - mu*sum(ai*xi for ai, xi in zip(a, xs))
sol = sp.solve([sp.diff(L, t) for t in xs] + [sum(xs) - 1, sum(ai*xi for ai, xi in zip(a, xs))], list(xs) + [lam, mu], dict=True)[0]
for i in range(n):
    assert sp.simplify(sol[xs[i]] - (S2 - S1*a[i])/D) == 0
assert sp.simplify(sol[lam] - 2*S2/D) == 0 and sp.simplify(sol[mu] + 2*S1/D) == 0
fmin = sp.simplify(sum(sol[t]**2 for t in xs))
assert sp.simplify(fmin - S2/D) == 0
print("n=4 symbolic: x_i = (S2 - S1 a_i)/D, lam = 2S2/D, mu = -2S1/D, min = S2/D  OK")
# D = n * sum (a_i - abar)^2
abar = S1/n
assert sp.expand(D - n*sum((t - abar)**2 for t in a)) == 0
print("D = n*sum(a_i-abar)^2 identity OK")

# random exact tests: compare with minimum-norm solution of the 2-constraint system (orthogonal projection)
random.seed(3)
for _ in range(300):
    n = random.randint(2, 7)
    av = [F(random.randint(-9, 9)) for _ in range(n)]
    if len(set(av)) == 1: continue
    s1 = sum(av); s2 = sum(t*t for t in av); Dv = n*s2 - s1*s1
    x = [(s2 - s1*t)/Dv for t in av]
    assert sum(x) == 1 and sum(t*u for t, u in zip(av, x)) == 0
    assert sum(t*t for t in x) == s2/Dv
    # x lies in span{1, a} (normal space) -> it is the min-norm point of the affine set
    M = sp.Matrix([[1]*n, [float(t) for t in av]]).T
    # random feasible perturbations never decrease the objective
    N = sp.Matrix([[1]*n, list(av)]).nullspace()
    for _k in range(5):
        if not N: break
        w = sum((sp.Rational(random.randint(-5, 5), random.randint(1, 4))*v for v in N), sp.zeros(n, 1))
        y = [sp.Rational(x[i].numerator, x[i].denominator) + w[i] for i in range(n)]
        assert sum(t**2 for t in y) >= sp.Rational((s2/Dv).numerator, (s2/Dv).denominator)
print("300 random exact instances: feasibility, value S2/D, and feasible perturbations OK")
print("example a=(0,1,2): x =", [str((5 - 3*t)/F(6)) for t in (0, 1, 2)], " min =", F(5, 6))
print("ALL CHECKS PASSED")
