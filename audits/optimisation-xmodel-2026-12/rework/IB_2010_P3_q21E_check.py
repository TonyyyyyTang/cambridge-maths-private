"""Exact rational verification for IB/2010/P3/q21E (symmetric invertible A & 3-card game)."""
from fractions import Fraction

# Payoff matrix A: a_ij = +(i+j) if i+j <= 4 else -(i+j), for i,j in {1,2,3}
A = [[Fraction(i + j if i + j <= 4 else -(i + j)) for j in range(1, 4)] for i in range(1, 4)]
print("Payoff matrix A:")
for row in A:
    print(" ", [str(x) for x in row])

# Check symmetry
for i in range(3):
    for j in range(3):
        assert A[i][j] == A[j][i]

# Determinant of 3x3
detA = (
    A[0][0] * (A[1][1]*A[2][2] - A[1][2]*A[2][1])
    - A[0][1] * (A[1][0]*A[2][2] - A[1][2]*A[2][0])
    + A[0][2] * (A[1][0]*A[2][1] - A[1][1]*A[2][0])
)
print(f"det(A) = {detA}")
assert detA == -228

# Solve A u = e = (1, 1, 1)^T
M = [A[i] + [Fraction(1)] for i in range(3)]
for col in range(3):
    piv = next(r for r in range(col, 3) if M[r][col] != 0)
    M[col], M[piv] = M[piv], M[col]
    pv = M[col][col]
    M[col] = [x / pv for x in M[col]]
    for r in range(3):
        if r != col and M[r][col] != 0:
            f = M[r][col]
            M[r] = [M[r][c] - f * M[col][c] for c in range(4)]
u = [M[i][3] for i in range(3)]
print(f"u = A^(-1) e = {[str(x) for x in u]}")
assert all(x > 0 for x in u)

s = sum(u)
v = Fraction(1) / s
p = [x * v for x in u]
print(f"e^T A^(-1) e = {s}")
print(f"Value v = {v} ({float(v):.4f})")
print(f"Optimal strategy p* = q* = {[str(x) for x in p]}")

assert v == Fraction(57, 25)
assert p == [Fraction(41, 50), Fraction(2, 25), Fraction(1, 10)]
assert sum(p) == 1

# Verify sufficient optimality conditions
Ap = [sum(A[i][j] * p[j] for j in range(3)) for i in range(3)]
pA = [sum(p[i] * A[i][j] for i in range(3)) for j in range(3)]
print(f"A q*   = {[str(x) for x in Ap]}")
print(f"p*^T A = {[str(x) for x in pA]}")
assert all(x == v for x in Ap) and all(x == v for x in pA)
print("ALL CHECKS PASSED")
