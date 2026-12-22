import sympy as sp
x = sp.symbols('x')
M = sp.Matrix([[x, 1, 1], [1 - x, 0, -1], [2, 2*x, 1]])
A = sp.Matrix([[2*x, 2*x - 1, -1], [x - 3, x - 2, 1], [2*x*(1 - x), 2*(1 - x**2), x - 1]])
assert sp.expand(M.det() - 3*(x - 1)) == 0
assert (M.adjugate() - A).applyfunc(sp.expand) == sp.zeros(3)
assert (M*A - 3*(x - 1)*sp.eye(3)).applyfunc(sp.expand) == sp.zeros(3)
assert (A*M - 3*(x - 1)*sp.eye(3)).applyfunc(sp.expand) == sp.zeros(3)
Inv = sp.Matrix([[2*x/(3*(x-1)), (2*x-1)/(3*(x-1)), -1/(3*(x-1))],
                 [(x-3)/(3*(x-1)), (x-2)/(3*(x-1)), 1/(3*(x-1))],
                 [-2*x/3, -2*(x+1)/3, sp.Rational(1, 3)]])
assert (M*Inv - sp.eye(3)).applyfunc(sp.simplify) == sp.zeros(3)
assert M.subs(x, 1).rank() == 2
for v in [0, -1, 2, 3, sp.I, 1 + sp.I, sp.Rational(1, 2)]:
    assert M.subs(x, v).rank() == 3
print("PASS det=3(x-1), adjugate, inverse, rank 2 at x=1 and 3 at sampled x != 1")
