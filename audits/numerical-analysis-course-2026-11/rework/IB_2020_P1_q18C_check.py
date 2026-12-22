"""Blind audit check, IB/2020/P1/q18C."""
import sympy as sp

x = sp.symbols('x')
def lag(nodes, k):
    return sp.prod([(x-c)/(nodes[k]-c) for j, c in enumerate(nodes) if j != k])

# (a) a_k = f_k with symbolic data.
X = [sp.Rational(-3, 2), 0, sp.Rational(1, 3), 2]
F = sp.symbols('f0:4')
p = sp.expand(sum(F[k]*lag(X, k) for k in range(4)))
assert all(sp.expand(p.subs(x, X[i]) - F[i]) == 0 for i in range(4)) and sp.degree(p, x) <= 3

# (b) w_k = int l_k, exact on P_{s-1}, on a general interval.
a, b = sp.Rational(-1, 2), 3
W = [sp.integrate(sp.expand(lag(X[1:], k)), (x, a, b)) for k in range(3)]
for d in range(3):
    assert sum(w*c**d for w, c in zip(W, X[1:])) == sp.integrate(x**d, (x, a, b))

# (c)
q = lambda n: sp.expand(sp.diff((x**2-1)**n, x, n)/(2**n*sp.factorial(n)))
I = lambda f: sp.integrate(sp.expand(f), (x, -1, 1))
assert sp.expand(q(4) - (35*x**4-30*x**2+3)/8) == 0
assert all(I(q(4)*x**k) == 0 for k in range(4))
r = sp.sqrt(30)
outer, inner = sp.sqrt((15+2*r)/35), sp.sqrt((15-2*r)/35)
c = [-outer, -inner, inner, outer]
w = [(18-r)/36, (18+r)/36, (18+r)/36, (18-r)/36]
assert all(sp.expand(q(4).subs(x, t)) == 0 for t in c)
assert abs(float(outer)-0.8611363115940526) < 1e-14 and abs(float(inner)-0.3399810435848563) < 1e-14
Q = lambda d: sp.expand(sum(u*t**d for u, t in zip(w, c)))
for d in range(8):
    assert sp.simplify(Q(d) - I(x**d)) == 0
assert sp.simplify(I(x**8) - Q(8)) != 0
assert I(q(4)**2) == sp.Rational(2, 9)
for k in range(4):                       # stated weights are int l_k
    assert abs(sp.N(I(sp.N(sp.expand(lag(c, k)), 30)) - w[k], 20)) < 1e-15

# Remark: with s = 5 other node sets give precision exactly 7 (Lobatto).
t = sp.sqrt(sp.Rational(3, 7))
n5 = [-1, -t, 0, t, 1]
w5 = [sp.Rational(1,10), sp.Rational(49,90), sp.Rational(32,45), sp.Rational(49,90), sp.Rational(1,10)]
S5 = lambda d: sp.simplify(sum(u*sp.Integer(1)*v**d if d else u for u, v in zip(w5, n5)))
assert all(S5(d) == I(x**d) for d in range(8)) and S5(8) != I(x**8)
print("PASS: a_k=f_k; w_k=int l_k; nodes +-sqrt((15+-2sqrt30)/35) exact to degree 7, not 8")
