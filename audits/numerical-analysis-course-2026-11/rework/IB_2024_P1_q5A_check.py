"""Newton form, recurrence and division count (blind rework)."""
import sympy as sp

x = sp.symbols("x")


def lagrange(X, F):
    return sp.expand(sum(F[j] * sp.prod([(x - X[i]) / (X[j] - X[i]) for i in range(len(X)) if i != j])
                         for j in range(len(X))))


def lead(X, F):  # definition of f[X]
    return sp.Poly(lagrange(X, F), x).coeff_monomial(x ** (len(X) - 1))


def table(X, F):  # recurrence, counting divisions
    T = {(i, i): F[i] for i in range(len(X))}
    count = 0
    for d in range(1, len(X)):
        for i in range(len(X) - d):
            T[i, i + d] = sp.expand((T[i + 1, i + d] - T[i, i + d - 1]) / (X[i + d] - X[i]))
            count += 1
    return T, count


X = [sp.Rational(v) for v in ("3", "-1", "1/2", "7", "0", "-5/3")]
F = sp.symbols("f0:6")
for n in range(6):
    T, c = table(X[:n + 1], F[:n + 1])
    assert c == n * (n + 1) // 2
    for (i, j), v in T.items():
        assert sp.expand(v - lead(X[i:j + 1], F[i:j + 1])) == 0
    N = F[0] + sum(T[0, k] * sp.prod([x - X[i] for i in range(k)]) for k in range(1, n + 1))
    assert sp.expand(N - lagrange(X[:n + 1], F[:n + 1])) == 0
    print(f"n = {n}: recurrence = leading coefficient, Newton = Lagrange, divisions = {c}")

# recurrence for k = 2 with fully symbolic nodes, against the leading coefficient of Lagrange
a, b, c, f, g, h = sp.symbols("a b c f g h")
rec = ((h - g) / (c - b) - (g - f) / (b - a)) / (c - a)
exp = f / ((a - b) * (a - c)) + g / ((b - a) * (b - c)) + h / ((c - a) * (c - b))
assert sp.simplify(rec - exp) == 0
print("symbolic-node recurrence holds for k = 2")
print("PASS IB/2024/P1/q5A")
