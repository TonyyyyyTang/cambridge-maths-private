"""f[...] is computed from the definition (leading coefficient of the interpolant), not from the recurrence."""
import random
import sympy as sp
t = sp.Symbol("t")
def dd(xs, fs):
    n = len(xs); V = sp.Matrix(n, n, lambda i, j: xs[i]**j)
    W = V.copy(); W[:, n-1] = sp.Matrix(fs)
    return W.det(method="berkowitz")/V.det(method="berkowitz")
def newton(xs, fs):
    p, w = sp.Integer(0), sp.Integer(1)
    for k in range(len(xs)):
        p += dd(xs[:k+1], fs[:k+1])*w; w *= t - xs[k]
    return p
def test(xs, fs, zero):
    p = newton(xs, fs)
    for x, f in zip(xs, fs): assert zero(p.subs(t, x) - f)
    for m in range(1, len(xs)):
        assert zero(dd(xs[:m+1], fs[:m+1])
                    - (dd(xs[1:m+1], fs[1:m+1]) - dd(xs[:m], fs[:m]))/(xs[m] - xs[0]))
    return p
for n in (0, 1, 2, 3):
    test(list(sp.symbols(f"x0:{n+1}")), list(sp.symbols(f"f0:{n+1}")),
         lambda e: sp.cancel(sp.together(e)) == 0)
random.seed(3)
for n in range(0, 7):
    for _ in range(4):
        xs = [sp.Rational(k, 5) for k in random.sample(range(-30, 30), n+1)]
        fs = [sp.Rational(random.randint(-40, 40), 7) for _ in xs]
        p = test(xs, fs, lambda e: e == 0)
        assert sp.expand(p - sum(f*sp.prod([(t-u)/(x-u) for u in xs if u != x])
                                 for x, f in zip(xs, fs))) == 0          # Lagrange form
print("PASS Newton form interpolates and equals Lagrange form; recurrence holds (symbolic n<=3, rational n<=6)")
