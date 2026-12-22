import sympy as sp

t = sp.symbols('t')
A = sp.Matrix([[5,0,3],[-1,-1,-1],[-6,0,-4]])
I = sp.eye(3)
assert sp.expand((t*I - A).det() - (t-2)*(t+1)**2) == 0
assert 3 - (A - 2*I).rank() == 1
assert 3 - (A + I).rank() == 1
assert A*sp.Matrix([1,0,-1]) == 2*sp.Matrix([1,0,-1])
assert A*sp.Matrix([0,1,0]) == -sp.Matrix([0,1,0])
Z = sp.zeros(3)
assert (A - 2*I)*(A + I)**2 == Z
# no proper divisor kills A
for p in (A - 2*I, A + I, (A - 2*I)*(A + I), (A + I)**2):
    assert p != Z
assert (A + I)*(A - 2*I) == sp.Matrix([[0,0,0],[3,0,3],[0,0,0]])
P = sp.Matrix.hstack(sp.Matrix([1,0,-1]), sp.Matrix([0,1,0]), sp.Matrix([1,0,-2]))
J = sp.Matrix([[2,0,0],[0,-1,1],[0,0,-1]])
assert P.det() != 0 and P.inv()*A*P == J

# general formulas for a, g, minimal polynomial on a larger Jordan matrix
def jb(l, k):
    return sp.Matrix(k, k, lambda i, j: l if i == j else (1 if j == i+1 else 0))
B = sp.diag(jb(3,3), jb(3,1), jb(3,2), jb(-2,2), jb(-2,2))
I10 = sp.eye(10)
assert 10 - (B-3*I10).rank() == 3 and 10 - (B+2*I10).rank() == 2
assert sp.expand((t*I10-B).det() - (t-3)**6*(t+2)**4) == 0
Z10 = sp.zeros(10)
assert (B-3*I10)**3*(B+2*I10)**2 == Z10
assert (B-3*I10)**2*(B+2*I10)**2 != Z10 and (B-3*I10)**3*(B+2*I10) != Z10
print("PASS: eigenvalue 2 (a=g=1), eigenvalue -1 (a=2,g=1), minimal polynomial (t-2)(t+1)^2")
