#!/usr/bin/env python3
"""Computational verification for IB/2008/P3/q1G (pure Python 3.13)."""

from fractions import Fraction
from itertools import combinations, product
import math


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def det_exact(M):
    """Exact integer determinant via Bareiss / Fraction Gaussian elimination."""
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    sign = 1
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if A[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return 0
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            sign = -sign
        for r in range(col + 1, n):
            factor = A[r][col] / A[col][col]
            for c in range(col, n):
                A[r][c] -= factor * A[col][c]
    prod = Fraction(sign)
    for i in range(n):
        prod *= A[i][i]
    assert prod.denominator == 1
    return prod.numerator


def submatrix(M, rows, cols):
    return [[M[r][c] for c in cols] for r in rows]


def determinantal_divisors(M):
    m, n = len(M), len(M[0])
    divs = []
    for k in range(1, min(m, n) + 1):
        g = 0
        for rs in combinations(range(m), k):
            for cs in combinations(range(n), k):
                d = abs(det_exact(submatrix(M, rs, cs)))
                g = math.gcd(g, d)
        divs.append(g)
    return divs


def verify_smith_normal_form():
    # Relators as columns (generators a, b, c, d):
    #   r1: 4a - 2b + 2c + 12d = 0
    #   r2:     -2b + 2c       = 0
    #   r3:      2b + 2c       = 0
    #   r4: 8a      + 4c + 24d = 0
    A = [
        [4,  0, 0,  8],
        [-2, -2, 2,  0],
        [2,  2, 2,  4],
        [12, 0, 0, 24],
    ]

    # Step-by-step elementary row and column operations recorded as U and V:
    U = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    V = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    M = [row[:] for row in A]

    def row_add(i, j, k):
        # R_i <- R_i + k * R_j
        for c in range(4):
            M[i][c] += k * M[j][c]
            U[i][c] += k * U[j][c]

    def row_neg(i):
        for c in range(4):
            M[i][c] = -M[i][c]
            U[i][c] = -U[i][c]

    def row_swap(i, j):
        M[i], M[j] = M[j], M[i]
        U[i], U[j] = U[j], U[i]

    def col_add(i, j, k):
        # C_i <- C_i + k * C_j
        for r in range(4):
            M[r][i] += k * M[r][j]
            V[r][i] += k * V[r][j]

    def col_swap(i, j):
        for r in range(4):
            M[r][i], M[r][j] = M[r][j], M[r][i]
            V[r][i], V[r][j] = V[r][j], V[r][i]

    # Perform reduction
    row_add(3, 0, -3)   # R4 <- R4 - 3*R1
    col_add(0, 1, -1)   # C1 <- C1 - C2
    col_add(3, 0, -2)   # C4 <- C4 - 2*C1
    row_add(2, 1, 1)    # R3 <- R3 + R2
    col_add(2, 1, 1)    # C3 <- C3 + C2
    col_add(3, 2, -1)   # C4 <- C4 - C3
    row_neg(1)          # R2 <- -R2
    row_swap(0, 1)      # R1 <-> R2
    col_swap(0, 1)      # C1 <-> C2

    expected_D = [
        [2, 0, 0, 0],
        [0, 4, 0, 0],
        [0, 0, 4, 0],
        [0, 0, 0, 0],
    ]
    assert M == expected_D, f"Got M={M}"
    assert mat_mul(mat_mul(U, A), V) == expected_D
    assert abs(det_exact(U)) == 1
    assert abs(det_exact(V)) == 1

    # Cross-check with determinantal divisors (coordinate-free invariant)
    D_divs = determinantal_divisors(A)
    assert D_divs == [2, 8, 32, 0], f"Unexpected determinantal divisors: {D_divs}"
    inv_factors = [
        D_divs[0],
        D_divs[1] // D_divs[0],
        D_divs[2] // D_divs[1],
        0,
    ]
    assert inv_factors == [2, 4, 4, 0]

    print("Smith Normal Form verification: PASSED")
    print(f"  U = {U}, det(U) = {det_exact(U)}")
    print(f"  V = {V}, det(V) = {det_exact(V)}")
    print(f"  U * A * V = {expected_D}")
    print(f"  Determinantal divisors D1..D4 = {D_divs} => invariant factors = {inv_factors}")
    return A, U, V


def verify_order_2_elements(A, U):
    # 1. Direct enumeration in C_2 x C_4 x C_4 (since Z has no nontrivial torsion, x4 must be 0)
    torsion_elems = list(product(range(2), range(4), range(4)))
    assert len(torsion_elems) == 32
    order_div_2 = [g for g in torsion_elems if all((2 * x) % m == 0 for x, m in zip(g, (2, 4, 4)))]
    order_eq_2 = [g for g in order_div_2 if g != (0, 0, 0)]
    assert len(order_div_2) == 8
    assert len(order_eq_2) == 7

    # 2. Independent verification in the original coordinates (a, b, c, d):
    # Check that an element x in Z^4 is 0 in G iff U*x lies in (2Z, 4Z, 4Z, {0}).
    def is_zero_in_G(v):
        y = [sum(U[i][j] * v[j] for j in range(4)) for i in range(4)]
        return (y[0] % 2 == 0) and (y[1] % 4 == 0) and (y[2] % 4 == 0) and (y[3] == 0)

    def in_G_eq(v1, v2):
        return is_zero_in_G([v1[i] - v2[i] for i in range(4)])

    # Check all 4 original relators are 0 in G
    for col in range(4):
        rel = [A[r][col] for r in range(4)]
        assert is_zero_in_G(rel), f"Relator {col} not zero!"

    # Check the 7 explicit order-2 elements in terms of (a, b, c, d):
    # f1 = -b + c = (0, -1, 1, 0) [order 2]
    # 2*f2 = 2a + 6d = (2, 0, 0, 6) [order 2]
    # 2*f3 = 2c = (0, 0, 2, 0) [order 2]
    basis_2tors = [
        (0, -1, 1, 0),
        (2, 0, 0, 6),
        (0, 0, 2, 0),
    ]
    explicit_order_2 = []
    for e1, e2, e3 in product((0, 1), repeat=3):
        if (e1, e2, e3) == (0, 0, 0):
            continue
        v = [e1 * basis_2tors[0][i] + e2 * basis_2tors[1][i] + e3 * basis_2tors[2][i] for i in range(4)]
        assert not is_zero_in_G(v), f"Element {v} unexpectedly zero"
        assert is_zero_in_G([2 * x for x in v]), f"2*{v} not zero"
        explicit_order_2.append(tuple(v))

    # Pairwise distinct in G
    for i in range(len(explicit_order_2)):
        for j in range(i + 1, len(explicit_order_2)):
            assert not in_G_eq(explicit_order_2[i], explicit_order_2[j])

    assert len(explicit_order_2) == 7

    # 3. Direct quotient check without using U at all:
    # For odd N (e.g. N=1, 3, 5), quotient G / <N*d> = Z^4 / <r1, r2, r3, r4, N*e4>
    # has the exact same 2-torsion as G (since N is odd).
    # Build this finite group directly via integer Hermite Normal Form of the 4x5 relation matrix!
    for N in (1, 3, 5):
        # Rows of H will be generators of the relation lattice in Z^4
        rels = [
            [4, -2, 2, 12],
            [0, -2, 2, 0],
            [0, 2, 2, 0],
            [8, 0, 4, 24],
            [0, 0, 0, N],
        ]
        # Compute upper-triangular row HNF of rels (4 columns)
        R = [row[:] for row in rels]
        pivot_row = 0
        for col in range(4):
            # Euclidean reduction in column `col` among rows >= pivot_row
            while True:
                nonzeros = [r for r in range(pivot_row, len(R)) if R[r][col] != 0]
                if not nonzeros:
                    break
                # Choose row with smallest positive abs value
                best = min(nonzeros, key=lambda r: abs(R[r][col]))
                R[pivot_row], R[best] = R[best], R[pivot_row]
                if R[pivot_row][col] < 0:
                    R[pivot_row] = [-x for x in R[pivot_row]]
                changed = False
                for r in range(pivot_row + 1, len(R)):
                    if R[r][col] != 0:
                        q = R[r][col] // R[pivot_row][col]
                        R[r] = [R[r][c] - q * R[pivot_row][c] for c in range(4)]
                        changed = True
                if not changed:
                    break
            # Reduce entries above pivot_row in column `col`
            if R[pivot_row][col] != 0:
                for r in range(pivot_row):
                    q = R[r][col] // R[pivot_row][col]
                    R[r] = [R[r][c] - q * R[pivot_row][c] for c in range(4)]
                pivot_row += 1
        H = R[:4]
        diag = [H[i][i] for i in range(4)]
        group_order = math.prod(diag)
        assert group_order == 32 * N, f"Expected order {32*N}, got {group_order}"

        # Enumerate all group elements via canonical HNF representatives:
        # every coset has a unique rep (x0, x1, x2, x3) with 0 <= x_i < H[i][i]
        def reduce_vec(v):
            w = list(v)
            for i in range(4):
                q = w[i] // H[i][i]
                for c in range(i, 4):
                    w[c] -= q * H[i][c]
            return tuple(w)

        count_ord2 = 0
        for rep in product(*(range(d) for d in diag)):
            if rep == (0, 0, 0, 0):
                continue
            if reduce_vec([2 * x for x in rep]) == (0, 0, 0, 0):
                count_ord2 += 1
        assert count_ord2 == 7, f"For N={N}, expected 7 elements of order 2, got {count_ord2}"

    print("Order-2 elements & independent HNF quotient verification: PASSED")
    print(f"  Torsion subgroup size: {len(torsion_elems)} (C_2 x C_4 x C_4)")
    print(f"  Elements with 2g = 0: {len(order_div_2)}; elements of exact order 2: {len(order_eq_2)}")
    print("  Independent HNF brute-force check on G/<N*d> for N in {1, 3, 5}: |G/<N*d>| = 32*N and count(order=2) = 7 in all cases.")


if __name__ == "__main__":
    A, U, V = verify_smith_normal_form()
    verify_order_2_elements(A, U)
