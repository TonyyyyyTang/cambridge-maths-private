import sympy as sp
A = sp.Matrix([[2, 1, 0], [0, 2, 1], [0, 0, 2]])
P = sp.Matrix([[1, 1, 1], [1, 1, 0], [1, 0, 0]])
B = sp.Matrix([[2, 0, 0], [1, 2, 0], [0, 1, 2]])
assert P.det() != 0
assert P.inv()*A*P == B and A*P == P*B
Q = sp.Matrix([[2, 1, 0], [0, 2, 1], [0, 0, 2]])   # range basis (2,0,0),(1,2,0),(0,1,2) as columns
assert Q.det() == 8
assert Q.inv()*A*sp.eye(3) == sp.eye(3)            # domain basis: standard
print("PASS matrix [[2,0,0],[1,2,0],[0,1,2]]; standard/image bases give the identity")
