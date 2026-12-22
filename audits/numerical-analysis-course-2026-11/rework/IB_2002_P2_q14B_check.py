"""Divided difference = coefficient of x^n in the interpolant (computed by a linear solve)."""
import random
from itertools import permutations
import sympy as sp

def dd(xs, fs):
    """Leading coefficient of the interpolant, straight from the definition."""
    n = len(xs)
    V = sp.Matrix(n, n, lambda i, j: xs[i]**j)
    W = V.copy(); W[:, n-1] = sp.Matrix(fs)
    return W.det(method="berkowitz") / V.det(method="berkowitz")   # Cramer

def drop(L, *k):
    return [v for i, v in enumerate(L) if i not in k]

def identities(xs, fs, zero):
    n = len(xs) - 1
    F = dd(xs, fs)
    om = lambda k: dd(drop(xs, k), drop(fs, k))
    assert zero(F - (om(0) - om(n))/(xs[n] - xs[0]))                       # (b)
    for i in range(n+1):
        for j in range(n+1):
            if i != j:
                assert zero(F - (om(i) - om(j))/(xs[j] - xs[i]))           # (c)
    for i in range(1, n):
        g = (xs[i] - xs[0])/(xs[n] - xs[0])
        assert zero(om(i) - g*om(n) - (1-g)*om(0))                         # (d)
        if n >= 2 and not xs[0].free_symbols:
            wrong = om(i) - (1-g)*om(n) - g*om(0)
            if g != sp.Rational(1, 2) and F != 0: assert not zero(wrong)   # gamma not swapped

for n in (1, 2, 3):   # fully symbolic nodes and values
    identities(list(sp.symbols(f"x0:{n+1}")), list(sp.symbols(f"f0:{n+1}")),
               lambda e: sp.cancel(sp.together(e)) == 0)
random.seed(1)
for n in range(1, 7):  # exact rationals, unordered nodes
    for _ in range(4):
        xs = [sp.Rational(k, 7) for k in random.sample(range(-40, 40), n+1)]
        fs = [sp.Rational(random.randint(-50, 50), 3) for _ in xs]
        identities(xs, fs, lambda e: e == 0)
        F = dd(xs, fs)
        t = sp.Symbol("t")
        assert F == sp.Poly(sp.interpolate(list(zip(xs, fs)), t), t).coeff_monomial(t**n)
        perms = permutations(range(n+1)) if n <= 3 else [random.sample(range(n+1), n+1) for _ in range(10)]
        for p in perms:
            assert dd([xs[k] for k in p], [fs[k] for k in p]) == F         # (a)
print("PASS symmetry, (b), (c), (d) hold symbolically for n<=3 and in exact rationals for n<=6")
