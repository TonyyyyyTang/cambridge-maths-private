from sympy import Matrix, symbols, ones, eye, solveset, S, factor
x = symbols('x', real=True)
M = lambda t: ones(4, 4) + (t - 1)*eye(4)
assert M(x).row(0) == Matrix([[x, 1, 1, 1]]) and M(x).row(3) == Matrix([[1, 1, 1, x]])
d = M(x).det()
assert (d - (x - 1)**3*(x + 3)).expand() == 0
assert solveset(d, x, S.Reals) == {1, -3}
assert M(1).rank() == 1 and M(-3).rank() == 3
one = ones(1, 4)
e = [eye(4).row(i) for i in range(4)]
# x = 1
assert all(M(1).row(i) == one for i in range(4))
assert Matrix.vstack(one, e[0], e[1], e[2]).det() != 0
# x = -3
W = [M(-3).row(i) for i in range(4)]
assert W[0] + W[1] + W[2] + W[3] == 0*one
assert Matrix.vstack(*W[:3]).rank() == 3
assert Matrix.vstack(*W[:3], e[3]).det() != 0
assert all(sum(w) == 0 for w in W)
print("PASS IB/2016/P4/q1F: det=(x-1)^3(x+3); x=1 dim 1, x=-3 dim 3; stated bases and extensions verified")
