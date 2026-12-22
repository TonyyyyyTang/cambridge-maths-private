"""Exact checks of the constructions in (i)-(iv), including the gliding hump."""
from fractions import Fraction as F
import random

random.seed(90)
sgn = lambda t: (t > 0) - (t < 0)

# (i) y = sgn x turns the series into sum |x_i|; e.g. x_i = (-1)^i/i has unbounded sums
h = sum(F((-1) ** i, i) * sgn((-1) ** i) for i in range(1, 1025))
assert h == sum(F(1, i) for i in range(1, 1025)) and h > 6   # >= 1 + 10/2

# (ii) y_i = (-1)^i i unbounded: choose |y_{i_k}| >= 2^k, x_{i_k} = sgn(y)/2^k
yv = lambda i: (-1) ** i * i
terms, norm, i = [], F(0), 0
for k in range(1, 13):
    i += 1
    while abs(yv(i)) < 2 ** k:
        i += 1
    xk = F(sgn(yv(i)), 2 ** k)
    norm += abs(xk)
    terms.append(xk * yv(i))
assert norm < 1 and all(t >= 1 for t in terms)

# (iii) gliding hump on x^(n) = (+-1/n,...,+-1/n,0,...): norm 1, coordinates -> 0
def row(n):
    r = random.Random(n)
    return [F(r.choice((-1, 1)), n) for _ in range(n)]

eps, N, y, chosen = F(1), 0, [], []
for k in range(1, 6):
    n = max(5 * N + 1, (chosen[-1] if chosen else 0) + 1)
    x = row(n)
    assert sum(map(abs, x)) == 1 and sum(map(abs, x[:N])) < eps / 5
    M = N + 1
    tail = sum(map(abs, x[M:]))
    while tail >= eps / 5:
        tail -= abs(x[M]); M += 1
    y += [sgn(t) for t in x[N:M]]
    chosen.append(n); N = M
y += [0] * (max(chosen) - len(y))
for n in chosen:
    assert sum(a * b for a, b in zip(row(n), y)) > eps / 5

# (iv) y^(n) = e_n: pairing with x is x_n -> 0, sup norm 1
x = [F(1, 2 ** i) for i in range(1, 60)]
for n in range(1, 60):
    e = [int(i == n) for i in range(1, 60)]
    assert sum(a * b for a, b in zip(x, e)) == F(1, 2 ** n) and max(map(abs, e)) == 1
print(f"PASS constructions (i),(ii),(iv) exact; gliding hump rows {chosen} all pair to > eps/5")
