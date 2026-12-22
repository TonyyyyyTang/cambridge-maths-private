"""Check the diagonalising basis of x^2+2xy+2y^2+2yz+3z^2."""
import sympy as sp
x, y, z, u, v, w = sp.symbols('x y z u v w', real=True)
Q = x**2 + 2*x*y + 2*y**2 + 2*y*z + 3*z**2
A = sp.hessian(Q, (x, y, z)) / 2
assert A == sp.Matrix([[1, 1, 0], [1, 2, 1], [0, 1, 3]])
assert sp.expand(Q - ((x + y)**2 + (y + z)**2 + 2*z**2)) == 0
P = sp.Matrix([[1, -1, 1], [0, 1, -1], [0, 0, 1]])   # columns f1, f2, f3
assert P.det() == 1
assert P.T * A * P == sp.diag(1, 1, 2)
X = P * sp.Matrix([u, v, w])
assert sp.expand(Q.subs({x: X[0], y: X[1], z: X[2]}, simultaneous=True)
                 - (u**2 + v**2 + 2*w**2)) == 0
minors = [A[:k, :k].det() for k in (1, 2, 3)]
assert minors == [1, 1, 2]
t = sp.symbols('t')
chi = sp.Poly(A.charpoly(t).as_expr(), t)
assert chi.count_roots(0, None) == 3 and chi.eval(0) != 0   # three distinct positive eigenvalues
print("PASS IB/2018/P4/q1E: P^T A P = diag(1,1,2), positive definite")
