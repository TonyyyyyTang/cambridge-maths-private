"""Exact checks for the Peano kernel of T[f]-f'(1/3), IB 2004 P3 q22A."""
from sympy import Rational as Q, symbols, integrate, diff, Function, simplify, exp, sin, factor

x, t = symbols('x t', real=True)


def L(f):
    v = lambda a: f.subs(x, a)
    return -Q(5, 3)*v(0) + Q(4, 3)*v(Q(1, 2)) + Q(1, 3)*v(1) - diff(f, x).subs(x, Q(1, 3))


for k in range(3):
    assert L(x**k + 0*x) == 0
assert L(x**3) == Q(1, 6)

pieces = [(0, Q(1, 3), Q(5, 6)*t**2),
          (Q(1, 3), Q(1, 2), Q(2, 3)*(Q(1, 2)-t)**2 + Q(1, 6)*(1-t)**2),
          (Q(1, 2), 1, Q(1, 6)*(1-t)**2)]

# pieces agree with the definition K = (1/2) L[(x-t)_+^2]
for a, b, K in pieces:
    for s in (Q(1, 7), Q(1, 2), Q(6, 7)):
        th = a + (b-a)*s
        plus = lambda y: max(y, 0)
        direct = (Q(4, 3)*plus(Q(1, 2)-th)**2 + Q(1, 3)*(1-th)**2 - 2*plus(Q(1, 3)-th))/2
        assert direct == K.subs(t, th) and direct > 0
# continuity at the breakpoints
assert pieces[0][2].subs(t, Q(1, 3)) == pieces[1][2].subs(t, Q(1, 3)) == Q(5, 54)
assert pieces[1][2].subs(t, Q(1, 2)) == pieces[2][2].subs(t, Q(1, 2)) == Q(1, 24)

parts = [integrate(K, (t, a, b)) for a, b, K in pieces]
c = sum(parts)
assert c == Q(1, 36)
# kernel formula reproduces L on test functions that are not cubics
for f in (x**4, x**5 - x**3, exp(x), sin(3*x)):
    rhs = sum(integrate((K*diff(f, x, 3).subs(x, t)).expand(), (t, a, b)) for a, b, K in pieces)
    assert abs((L(f) - rhs).evalf(40)) < Q(1, 10**30), f
assert L(x**3)/6 == c
print("integral pieces", parts, "sum", c)
print("PASS IB_2004_P3_q22A: K>=0, kernel formula verified, c = 1/36 attained by x^3")
