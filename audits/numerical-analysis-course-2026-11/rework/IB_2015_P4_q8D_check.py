"""Newton form = Lagrange form, with the divided difference as leading coefficient."""
import sympy as sp

x = sp.symbols("x")


def lagrange(X, F):
    return sp.expand(sum(F[j] * sp.prod([(x - X[i]) / (X[j] - X[i]) for i in range(len(X)) if i != j])
                         for j in range(len(X))))


def dd(X, F):  # definition: coefficient of x^k in the interpolant at X (k = len(X) - 1)
    return sp.Poly(lagrange(X, F), x).coeff_monomial(x ** (len(X) - 1))


def newton(X, F):
    return sp.expand(F[0] + sum(dd(X[:k + 1], F[:k + 1]) * sp.prod([x - X[i] for i in range(k)])
                                for k in range(1, len(X))))


# arbitrary data on unordered, unequally spaced nodes; n = 0,...,5
X = [sp.Rational(v) for v in ("3", "-1", "1/2", "7", "0", "-5/3")]
F = sp.symbols("f0:6")
for n in range(6):
    L, N = lagrange(X[:n + 1], F[:n + 1]), newton(X[:n + 1], F[:n + 1])
    assert sp.expand(L - N) == 0
    assert all(sp.expand(N.subs(x, X[i]) - F[i]) == 0 for i in range(n + 1))
print("Newton = Lagrange with symbolic values for n = 0..5")

# symbolic nodes, n = 2
S, G = sp.symbols("s0:3"), sp.symbols("g0:3")
def lag(k):
    return sum(G[j] * sp.prod([(x - S[i]) / (S[j] - S[i]) for i in range(k + 1) if i != j]) for j in range(k + 1))
for k in (1, 2):
    c = sum(G[j] / sp.prod([S[j] - S[i] for i in range(k + 1) if i != j]) for j in range(k + 1))
    assert sp.simplify(lag(k) - lag(k - 1) - c * sp.prod([x - S[i] for i in range(k)])) == 0
print("p_k - p_{k-1} = f[x0..xk] prod(x - xi) with symbolic nodes, k = 1, 2")

# degenerate case: data from a polynomial of lower degree
X2 = X[:4]; F2 = [v ** 2 for v in X2]
assert lagrange(X2, F2) == x ** 2 and dd(X2, F2) == 0
print("quadratic data at 4 points: f[x0..x3] = 0 and deg p_3 = 2 < 3")
# nested evaluation: n multiplications
cs = [F[0]] + [dd(X[:k + 1], F[:k + 1]) for k in range(1, 6)]
v, mult = cs[5], 0
for k in range(4, -1, -1):
    v = v * (x - X[k]) + cs[k]; mult += 1
assert mult == 5 and sp.expand(v - lagrange(X, list(F))) == 0
print("nested evaluation of the Newton form agrees, n = 5 uses", mult, "multiplications")
print("PASS IB/2015/P4/q8D")
