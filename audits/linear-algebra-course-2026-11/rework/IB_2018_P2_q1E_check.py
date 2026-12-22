from sympy import Matrix, eye, zeros, Rational, randMatrix
G = Matrix([[1, 2, 3, 4], [5, 6, 7, 8]])          # rows span U
F = Matrix([[1, -2, 1, 0], [2, -3, 0, 1]])        # rows: claimed basis of U^0
assert G.rank() == 2 and F.rank() == 2
assert G*F.T == zeros(2, 2)
N = Matrix.hstack(*G.nullspace())
assert N.shape == (4, 2)
assert Matrix.hstack(N, F.T).rank() == 2          # same span as the full null space
alt = Matrix([[1, -2, 1, 0], [0, 1, -2, 1]])      # equivalent basis
assert G*alt.T == zeros(2, 2) and Matrix.vstack(F, alt).rank() == 2 and alt.rank() == 2
# dual basis in coordinates: rows of P^{-1} are dual to columns of P
P = Matrix([[1, 2, 0, 1], [0, 1, 3, 0], [1, 0, 1, 2], [0, 0, 1, 1]])
assert P.det() != 0
D = P.inv(); assert D*P == eye(4) and D.rank() == 4
f = Matrix([[3, -1, 4, 2]])
assert sum(((f*P[:, i])[0]*D[i, :] for i in range(4)), zeros(1, 4)) == f
print("PASS: U^0 = span{x1*-2x2*+x3*, 2x1*-3x2*+x4*}, dimension 2")
