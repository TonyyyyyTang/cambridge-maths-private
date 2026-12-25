"""Exact rational verification for IB/2017/P3/q21H (antisymmetric number game)."""
from fractions import Fraction

def payoff_matrix(n):
    A = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            diff = i - j
            if diff == 0:
                A[i][j] = Fraction(0)
            elif diff == 1:
                A[i][j] = Fraction(1)
            elif diff == -1:
                A[i][j] = Fraction(-1)
            elif diff >= 2:
                A[i][j] = Fraction(-2)
            else:  # diff <= -2
                A[i][j] = Fraction(2)
    return A

for n in [3, 4, 5, 6, 10]:
    A = payoff_matrix(n)
    # Verify antisymmetry
    for i in range(n):
        for j in range(n):
            assert A[i][j] == -A[j][i]
    p = [Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)] + [Fraction(0)] * (n - 3)
    assert sum(p) == 1 and all(x >= 0 for x in p)
    pA = [sum(p[i] * A[i][j] for i in range(n)) for j in range(n)]
    Ap = [sum(A[i][j] * p[j] for j in range(n)) for i in range(n)]
    assert all(x >= 0 for x in pA)
    assert all(x <= 0 for x in Ap)
    # Check strict inequalities for j >= 4 (index >= 3) proving uniqueness
    assert pA[:3] == [0, 0, 0]
    if n >= 4:
        assert pA[3] == Fraction(5, 4)
        assert all(x == Fraction(2) for x in pA[4:])
        assert Ap[3] == Fraction(-5, 4)
        assert all(x == Fraction(-2) for x in Ap[4:])
    print(f"n={n}: p*^T A = {[str(x) for x in pA]}, A q* = {[str(x) for x in Ap]}")

print("ALL CHECKS PASSED")
