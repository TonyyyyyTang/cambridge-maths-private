"""Polarisation for sesquilinear forms: exact check with symbolic matrices, n=3."""
import sympy as sp
n = 3
M = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"m{i}{j}"))      # arbitrary complex, not Hermitian
v = sp.Matrix([sp.Symbol(f"a{i}", real=True) + sp.I*sp.Symbol(f"b{i}", real=True) for i in range(n)])
w = sp.Matrix([sp.Symbol(f"c{i}", real=True) + sp.I*sp.Symbol(f"d{i}", real=True) for i in range(n)])
first = lambda x, y: (x.T*M*y.conjugate())[0]    # linear in the first variable
second = lambda x, y: (x.conjugate().T*M*y)[0]   # linear in the second variable
I = sp.I
for chi, s in ((first, 1), (second, -1)):
    q = lambda x: chi(x, x)
    # 2 chi(v,w) = [q(v+w)-q(v)-q(w)] + s*i*[q(v+iw)-q(v)-q(w)]
    rhs = (q(v+w)-q(v)-q(w)) + s*I*(q(v+I*w)-q(v)-q(w))
    assert sp.expand(rhs - 2*chi(v, w)) == 0
# hence q == 0 forces M == 0: solve the linear system from the vectors used in the proof
eqs = []
basis = [sp.eye(n)[:, i] for i in range(n)]
for x in basis:
    eqs.append(first(x, x))
    for y in basis:
        eqs += [first(x+y, x+y), first(x+I*y, x+I*y)]
sol = sp.solve(eqs, list(M), dict=True)
assert sol == [{m: 0 for m in M}]
# second part: phi(av,aw) is sesquilinear with matrix P^T M conj(P)
P = sp.Matrix(n, n, lambda i, j: sp.Integer((i+2*j) % 3) + I*((i*j) % 2))
assert sp.expand(first(P*v, P*w) - (v.T*(P.T*M*P.conjugate())*w.conjugate())[0]) == 0
# contrast: over the reals the statement fails (rotation by a right angle, bilinear form)
J = sp.Matrix([[0, 1], [-1, 0]]); x = sp.Matrix(sp.symbols("x y", real=True))
assert sp.expand((x.T*J*x)[0]) == 0 and J != sp.zeros(2)
print("PASS: polarisation identity exact in both conventions; zero diagonal forces zero form")
