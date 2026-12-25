#!/usr/bin/env python3
"""Pure Python 3.13 computational verification for IB/2014/P4/q2E."""

import math


def mat_mul(X: list[list[int]], Y: list[list[int]]) -> list[list[int]]:
    m, k, n = len(X), len(Y), len(Y[0])
    return [[sum(X[i][t] * Y[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def det3(M: list[list[int]]) -> int:
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def smith_normal_form(matrix: list[list[int]]) -> list[int]:
    """Independent general Smith Normal Form over Z returning diagonal entries."""
    M = [row[:] for row in matrix]
    rows, cols = len(M), len(M[0])
    i = 0
    while i < rows and i < cols:
        # Find smallest non-zero absolute value in submatrix M[i:, i:]
        best = None
        for r in range(i, rows):
            for c in range(i, cols):
                if M[r][c] != 0:
                    if best is None or abs(M[r][c]) < abs(M[best[0]][best[1]]):
                        best = (r, c)
        if best is None:
            break
        r0, c0 = best
        M[i], M[r0] = M[r0], M[i]
        for r in range(rows):
            M[r][i], M[r][c0] = M[r][c0], M[r][i]
        if M[i][i] < 0:
            M[i] = [-x for x in M[i]]

        # Reduce row i and col i until pivot divides all of them and submatrix
        changed = True
        while changed:
            changed = False
            piv = M[i][i]
            # Eliminate column i below i
            for r in range(i + 1, rows):
                if M[r][i] != 0:
                    q = M[r][i] // piv
                    for c in range(i, cols):
                        M[r][c] -= q * M[i][c]
                    if M[r][i] != 0:
                        M[i], M[r] = M[r], M[i]
                        if M[i][i] < 0:
                            M[i] = [-x for x in M[i]]
                        changed = True
                        break
            if changed:
                continue
            # Eliminate row i to the right of i
            for c in range(i + 1, cols):
                if M[i][c] != 0:
                    q = M[i][c] // piv
                    for r in range(i, rows):
                        M[r][c] -= q * M[r][i]
                    if M[i][c] != 0:
                        for r in range(rows):
                            M[r][i], M[r][c] = M[r][c], M[r][i]
                        if M[i][i] < 0:
                            M[i] = [-x for x in M[i]]
                        changed = True
                        break
            if changed:
                continue
            # Check divisibility of remaining submatrix by pivot
            for r in range(i + 1, rows):
                for c in range(i + 1, cols):
                    if M[r][c] % M[i][i] != 0:
                        for cc in range(i, cols):
                            M[i][cc] += M[r][cc]
                        changed = True
                        break
                if changed:
                    break
        i += 1
    return [M[k][k] for k in range(min(rows, cols))]


def in_relation_lattice(v: tuple[int, int, int]) -> bool:
    """Exact test whether v = (x, y, z) lies in K = span_Z((3,6,3), (0,9,9), (-3,3,6))."""
    # Since r3 = r2 - r1, K = span_Z(r1, r2) with r1=(3,6,3), r2=(0,9,9) linearly independent.
    # Solve s*(3,6,3) + t*(0,9,9) = (x, y, z):
    x, y, z = v
    if x % 3 != 0:
        return False
    s = x // 3
    rem_y = y - 6 * s
    if rem_y % 9 != 0:
        return False
    t = rem_y // 9
    return 3 * s + 9 * t == z


def test_matrix_and_snf() -> None:
    # Columns are relations: 3a+6b+3c=0, 9b+9c=0, -3a+3b+6c=0
    A = [
        [3, 0, -3],
        [6, 9, 3],
        [3, 9, 6],
    ]
    P = [
        [1, 0, 0],
        [-2, 1, 0],
        [1, -1, 1],
    ]
    P_inv = [
        [1, 0, 0],
        [2, 1, 0],
        [1, 1, 1],
    ]
    Q = [
        [1, 0, 1],
        [0, 1, -1],
        [0, 0, 1],
    ]
    I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    D = [[3, 0, 0], [0, 9, 0], [0, 0, 0]]

    assert det3(P) == 1 and det3(Q) == 1
    assert mat_mul(P, P_inv) == I3 and mat_mul(P_inv, P) == I3
    assert mat_mul(mat_mul(P, A), Q) == D

    # Determinantal divisors
    d1 = math.gcd(*[abs(A[i][j]) for i in range(3) for j in range(3)])
    minors2 = []
    for r1 in range(3):
        for r2 in range(r1 + 1, 3):
            for c1 in range(3):
                for c2 in range(c1 + 1, 3):
                    minors2.append(abs(A[r1][c1] * A[r2][c2] - A[r1][c2] * A[r2][c1]))
    d2 = math.gcd(*minors2)
    d3 = abs(det3(A))
    assert d1 == 3 and d2 == 27 and d3 == 0
    assert all(m == 27 for m in minors2)

    # Independent general SNF on A and A^T
    A_T = [[A[j][i] for j in range(3)] for i in range(3)]
    assert smith_normal_form(A) == [3, 9, 0]
    assert smith_normal_form(A_T) == [3, 9, 0]

    print("1. Matrix, unimodular change of basis, minors, and SNF checks PASSED:")
    print(f"   P * A * Q = diag(3, 9, 0), det(P) = {det3(P)}, det(Q) = {det3(Q)}")
    print(f"   Determinantal divisors: d_1 = {d1}, d_2 = {d2}, d_3 = {d3}")
    print(f"   Independent SNF(A) = {smith_normal_form(A)}, SNF(A^T) = {smith_normal_form(A_T)}")


def test_isomorphism_and_order3_elements() -> None:
    # Explicit homomorphism Phi: Z^3 -> Z/3Z x Z/9Z x Z
    def phi(v: tuple[int, int, int]) -> tuple[int, int, int]:
        x, y, z = v
        return (x % 3, (-2 * x + y) % 9, x - y + z)

    # Relations map to 0
    r1, r2, r3 = (3, 6, 3), (0, 9, 9), (-3, 3, 6)
    assert r3 == tuple(r2[i] - r1[i] for i in range(3))
    assert phi(r1) == (0, 0, 0)
    assert phi(r2) == (0, 0, 0)
    assert phi(r3) == (0, 0, 0)

    # Verify ker(phi) == K on all vectors in [-10, 10]^3
    for x in range(-10, 11):
        for y in range(-10, 11):
            for z in range(-10, 11):
                v = (x, y, z)
                assert (phi(v) == (0, 0, 0)) == in_relation_lattice(v)

    # Count elements of order 3 in H = Z/3Z x Z/9Z x Z (testing z in [-20, 20])
    order3_H = []
    for x in range(3):
        for y in range(9):
            for z in range(-20, 21):
                if (3 * x) % 3 == 0 and (3 * y) % 9 == 0 and 3 * z == 0:
                    if (x, y, z) != (0, 0, 0):
                        order3_H.append((x, y, z))
    assert len(order3_H) == 8

    # Verify explicit representatives in Z^3/K using u=(1,2,1), v=(0,1,1)
    u = (1, 2, 1)
    v = (0, 1, 1)
    reps = []
    for alpha in range(3):
        for beta in range(3):
            if alpha == 0 and beta == 0:
                continue
            g = tuple(alpha * u[i] + 3 * beta * v[i] for i in range(3))
            # Check 3g in K and g not in K
            assert in_relation_lattice(tuple(3 * c for c in g))
            assert not in_relation_lattice(g)
            reps.append(g)
    assert len(reps) == 8
    # Pairwise distinct modulo K
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            diff = tuple(reps[i][k] - reps[j][k] for k in range(3))
            assert not in_relation_lattice(diff)
    assert {phi(g) for g in reps} == set(order3_H)

    print("2. Isomorphism and explicit order-3 element checks PASSED:")
    print(f"   ker(Phi) == K verified on all 21^3 = {21**3} integer triples in [-10, 10]^3.")
    print(f"   Elements of order 3 in Z/3Z x Z/9Z x Z: count = {len(order3_H)}")
    print(f"   Explicit elements in H: {order3_H}")
    print(f"   Explicit lifts in Z^3 (as (a,b,c)-coeffs): {reps}")


def test_finite_quotients_directly() -> None:
    """
    Independently build finite quotients G / <N*c> directly from the 4 relations
    3a+6b+3c=0, 9b+9c=0, -3a+3b+6c=0, N*c=0 via integer Hermite/SNF and brute-force
    coset enumeration, without using our hand change of basis!
    When gcd(N, 3) = 1, G / <N*c> has the exact same 3-torsion as G.
    When 3 | N, the Z/NZ factor adds extra 3-torsion (3^3 - 1 = 26 elements of order 3).
    """
    print("3. Independent finite-quotient checks G / <N*c>:")
    for N in [1, 2, 3, 4, 5, 7]:
        # Relations as columns of 3x4 matrix
        M = [
            [3, 0, -3, 0],
            [6, 9, 3, 0],
            [3, 9, 6, N],
        ]
        snf = smith_normal_form(M)
        order = math.prod(snf)
        assert order == 27 * N

        # Brute-force finite group elements via exact cosets in Z^3 / span(M)
        # Solve M_full * lam = v using 3 independent columns (r1=(3,6,3), r2=(0,9,9), r4=(0,0,N))
        # Det of [r1, r2, r4] = 3 * 9 * N = 27*N, so unique canonical representative exists!
        # Find canonical reps by reducing (x,y,z) mod r1, r2, r4:
        # Since r1=(3,6,3), r2=(0,9,9), r4=(0,0,N) is lower-triangular!
        def reduce_vec(x: int, y: int, z: int) -> tuple[int, int, int]:
            q1, x = divmod(x, 3)
            y -= 6 * q1
            z -= 3 * q1
            q2, y = divmod(y, 9)
            z -= 9 * q2
            z %= N
            return (x, y, z)

        # Verify r3 = (-3, 3, 6) reduces to (0, 0, 0) in this quotient!
        assert reduce_vec(-3, 3, 6) == (0, 0, 0)
        assert reduce_vec(3, 6, 3) == (0, 0, 0)
        assert reduce_vec(0, 9, 9) == (0, 0, 0)
        assert reduce_vec(0, 0, N) == (0, 0, 0)

        elems = [(x, y, z) for x in range(3) for y in range(9) for z in range(N)]
        assert len(elems) == 27 * N
        ord3 = [
            e for e in elems
            if e != (0, 0, 0) and reduce_vec(3 * e[0], 3 * e[1], 3 * e[2]) == (0, 0, 0)
        ]
        expected_ord3 = 26 if N % 3 == 0 else 8
        assert len(ord3) == expected_ord3, f"N={N}: got {len(ord3)}, expected {expected_ord3}"
        print(f"   N = {N}: SNF = {snf}, |G/<{N}c>| = {order}, #order-3 elements = {len(ord3)} (expected {expected_ord3})")


if __name__ == "__main__":
    test_matrix_and_snf()
    test_isomorphism_and_order3_elements()
    test_finite_quotients_directly()
    print("\nALL CHECKS PASSED.")
