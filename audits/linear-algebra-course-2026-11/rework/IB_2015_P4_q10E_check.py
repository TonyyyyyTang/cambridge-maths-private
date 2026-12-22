import sympy as sp

v = [sp.Matrix(c) for c in ([1,3,3,-1,1],[4,1,3,2,1],[3,2,1,2,3],[2,2,5,-1,-1])]
S = sp.Matrix.hstack(*v)
one = sp.ones(5, 1)
assert S.rank() == 3
assert v[0] + v[1] == v[2] + v[3]
assert sp.Matrix.hstack(*v[:3]).rank() == 3
assert sp.Matrix.hstack(*v[:3])[:3, :].det() == 25

M = sp.Matrix.hstack(v[0], v[1], -v[2], -v[3], sp.zeros(5, 1))
assert M == sp.Matrix([[1,4,-3,-2,0],[3,1,-2,-2,0],[3,3,-1,-5,0],[-1,2,-2,1,0],[1,1,-3,1,0]])
assert M * one == sp.zeros(5, 1)
assert M.rank() == 3 and sp.Matrix.hstack(M, S).rank() == 3

# direct linear algebra on the 25 entries of T
T = sp.Matrix(5, 5, sp.symbols('t0:25'))
ann = sp.Matrix.hstack(*S.T.nullspace()).T      # W = ker(ann)
assert ann.shape == (2, 5)
eqK = list(T * one)
eqL = list(ann * T)
jac = lambda eqs: sp.Matrix(eqs).jacobian(list(T))
sp_K, sp_L = jac(eqK).nullspace(), jac(eqL).nullspace()
both = jac(eqK + eqL).nullspace()
assert (len(sp_K), len(sp_L), len(both)) == (20, 15, 12)
assert sp.Matrix.hstack(*sp_K, *sp_L).rank() == 23

# dimension formula on the two spaces of maps
assert 20 + 15 == 12 + 23
print("PASS: dim W=3, v1+v2=v3+v4, matrix verified, (i) 12, (ii) 23")
