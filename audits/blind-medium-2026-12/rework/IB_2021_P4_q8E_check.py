import random
from sympy import Matrix, symbols, expand, diag, I, conjugate
x, y, z = symbols('x y z', real=True)
A = Matrix([[1, 1, 1], [1, 1, -1], [1, -1, 2]]); X = Matrix([x, y, z])
assert expand((X.T*A*X)[0] - (x**2+y**2+2*z**2+2*x*y+2*x*z-2*y*z)) == 0
B = Matrix([[1, 0, 0], [-1, 0, 1], [-3, 1, 2]]).T      # columns = new basis
assert B.T*A*B == diag(1, 1, -4) and B.det() != 0
assert expand((x+y+z)**2+(z-2*y)**2-4*y**2-(X.T*A*X)[0]) == 0
ev = [r.evalf() for r in A.charpoly().nroots()]
pos = sum(1 for r in ev if r > 0); neg = sum(1 for r in ev if r < 0)
assert (pos, neg) == (2, 1) and A.rank() == 3
# Hermitian change of basis, w_i = sum_j p_ij v_j, form linear in the first variable
random.seed(2); r = lambda: random.randint(-4, 4)
n = 3; H = Matrix(n, n, lambda i, j: r()+I*r()); H = H + H.H
P = Matrix(n, n, lambda i, j: r()+I*r())
form = lambda u, v: expand((u.T*H*v.conjugate())[0])
G = Matrix(n, n, lambda i, j: form(P[i, :].T, P[j, :].T))
assert (G - P*H*P.H).applyfunc(expand) == Matrix.zeros(n)
assert (G - P.T*H*P.conjugate()).applyfunc(expand) != Matrix.zeros(n)
# inertia is preserved by congruence, eigenvalues are not
import numpy as np
rng = np.random.default_rng(0); An = np.array(A.tolist(), float)
for _ in range(200):
    S = rng.normal(size=(3, 3)); e = np.linalg.eigvalsh(S@An@S.T); assert (e > 0).sum() == 2 and (e < 0).sum() == 1
print("OK: eigenvalues", ev, "rank 3, signature 1")
