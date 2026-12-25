"""Exact rational verification for IB/2003/P3/q5H (4x3 zero-sum game)."""
from fractions import Fraction

M = [
    [Fraction(4), Fraction(-2), Fraction(-5)],
    [Fraction(-2), Fraction(4), Fraction(3)],
    [Fraction(-3), Fraction(6), Fraction(2)],
    [Fraction(3), Fraction(-8), Fraction(-6)],
]

# Verify iterated strict dominance
# 1) Row A1 strictly dominates Row A4
assert all(M[0][j] > M[3][j] for j in range(3))
# 2) Among {A1, A2, A3}, Col B3 strictly dominates Col B2 (B minimises)
assert all(M[i][2] < M[i][1] for i in [0, 1, 2])
# 3) Among {B1, B3}, Row A2 strictly dominates Row A3
assert all(M[1][j] > M[2][j] for j in [0, 2])

# Reduced 2x2 matrix on {A1, A2} x {B1, B3}
a, b = M[0][0], M[0][2]
c, d = M[1][0], M[1][2]
det = (a - b - c + d)
p1 = (d - c) / det
p2 = (a - b) / det
q1 = (d - b) / det
q3 = (a - c) / det
v = (a*d - b*c) / det

p = [p1, p2, Fraction(0), Fraction(0)]
q = [q1, Fraction(0), q3]

print(f"Value v = {v}")
print(f"Optimal strategy for A: p = {[str(x) for x in p]}")
print(f"Optimal strategy for B: q = {[str(x) for x in q]}")

assert sum(p) == 1 and all(x >= 0 for x in p)
assert sum(q) == 1 and all(x >= 0 for x in q)

# Verify minimax optimality against full 4x3 matrix
pM = [sum(p[i] * M[i][j] for i in range(4)) for j in range(3)]
Mq = [sum(M[i][j] * q[j] for j in range(3)) for i in range(4)]
print(f"p^T M = {[str(x) for x in pM]} (all >= v = {v})")
print(f"M q   = {[str(x) for x in Mq]} (all <= v = {v})")

assert all(x >= v for x in pM)
assert all(x <= v for x in Mq)
assert v == Fraction(1, 7)
assert p == [Fraction(5, 14), Fraction(9, 14), Fraction(0), Fraction(0)]
assert q == [Fraction(4, 7), Fraction(0), Fraction(3, 7)]
# Verify uniqueness of A's optimal strategy: (Mq)_3 < v and (Mq)_4 < v => p3=p4=0
assert Mq[2] < v and Mq[3] < v
print("ALL CHECKS PASSED")
