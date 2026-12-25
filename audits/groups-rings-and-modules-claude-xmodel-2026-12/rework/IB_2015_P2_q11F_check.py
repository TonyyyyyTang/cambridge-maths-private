"""Computational verification for IB/2015/P2/q11F.

Part (a):
  f: Z^3 -> Z^4 given by f(a, b, c) = (a+2b+8c, 2a-2b+4c, -2b+12c, 2a-4b+4c).
  Verifies:
    - Step-by-step unimodular reduction P * A * Q = D = diag(1, 2, 12) (4x3)
    - P in GL_4(Z), Q in GL_3(Z) with exact integer inverses
    - Independent determinantal divisors (gcds of 1x1, 2x2, 3x3 minors)
    - ker(f) = {0} and im(f) ~= Z^3
    - Explicit isomorphism Z^4 / im(f) ~= Z/2Z (+) Z/12Z (+) Z
      ~= Z/2Z (+) Z/4Z (+) Z/3Z (+) Z
    - Independent direct enumeration of the torsion subgroup (W cap Z^4) / im(f)
      without using P or Q (order 24, exponent 12, exact order distribution).

Part (b):
  R = {q/r in Q : gcd(p, r) = 1} for prime p.
  Verifies for p in {2, 3, 5, 7, 11}:
    - Subring and integral domain closure
    - Canonical form x = p^n * u (n >= 0, u in R^x) and well-definedness of phi(x) = v_p(x)
    - Axiom 1: phi(ab) = phi(a) + phi(b) >= phi(a)
    - Axiom 2: division algorithm a = q*b + r with q, r in R and (r == 0 or phi(r) < phi(b))
    - Iterated Euclidean algorithm producing Bezout identities in R.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from typing import List, Tuple


# =============================================================================
# Matrix helpers (exact integer arithmetic)
# =============================================================================

def mat_mul(X: List[List[int]], Y: List[List[int]]) -> List[List[int]]:
    m, k, n = len(X), len(Y), len(Y[0])
    assert len(X[0]) == k
    return [
        [sum(X[i][t] * Y[t][j] for t in range(k)) for j in range(n)]
        for i in range(m)
    ]


def mat_vec(X: List[List[int]], v: Tuple[int, ...]) -> Tuple[int, ...]:
    return tuple(sum(X[i][j] * v[j] for j in range(len(v))) for i in range(len(X)))


def eye(n: int) -> List[List[int]]:
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def det_int(M: List[List[int]]) -> int:
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    total = 0
    for c in range(n):
        sub = [[M[r][j] for j in range(n) if j != c] for r in range(1, n)]
        total += ((-1) ** c) * M[0][c] * det_int(sub)
    return total


def inv_unimodular(M: List[List[int]]) -> List[List[int]]:
    n = len(M)
    d = det_int(M)
    assert d in (-1, 1), f"Matrix not unimodular: det={d}"
    adj = []
    for i in range(n):
        row = []
        for j in range(n):
            sub = [[M[r][c] for c in range(n) if c != i] for r in range(n) if r != j]
            cof = ((-1) ** (i + j)) * det_int(sub)
            row.append(cof // d)
        adj.append(row)
    assert mat_mul(M, adj) == eye(n)
    assert mat_mul(adj, M) == eye(n)
    return adj


# =============================================================================
# Part (a) verification
# =============================================================================

def f_map(a: int, b: int, c: int) -> Tuple[int, int, int, int]:
    return (
        a + 2 * b + 8 * c,
        2 * a - 2 * b + 4 * c,
        -2 * b + 12 * c,
        2 * a - 4 * b + 4 * c,
    )


def verify_part_a() -> None:
    print("=== Part (a) Verification ===")
    A = [
        [1, 2, 8],
        [2, -2, 4],
        [0, -2, 12],
        [2, -4, 4],
    ]
    # Verify A matches f_map on standard basis
    for j, e in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
        col = tuple(A[i][j] for i in range(4))
        assert col == f_map(*e)

    # Track the exact step-by-step elementary row/column operations from the hand proof
    M = [row[:] for row in A]
    P = eye(4)
    Q = eye(3)

    def row_add(dst: int, src: int, k: int) -> None:
        for j in range(3):
            M[dst][j] += k * M[src][j]
        for j in range(4):
            P[dst][j] += k * P[src][j]

    def row_swap(i: int, j: int) -> None:
        M[i], M[j] = M[j], M[i]
        P[i], P[j] = P[j], P[i]

    def row_neg(i: int) -> None:
        M[i] = [-x for x in M[i]]
        P[i] = [-x for x in P[i]]

    def col_add(dst: int, src: int, k: int) -> None:
        for i in range(4):
            M[i][dst] += k * M[i][src]
        for i in range(3):
            Q[i][dst] += k * Q[i][src]

    # Step 1: R2 <- R2 - 2 R1; R4 <- R4 - 2 R1
    row_add(1, 0, -2)
    row_add(3, 0, -2)
    assert M == [[1, 2, 8], [0, -6, -12], [0, -2, 12], [0, -8, -12]]

    # Step 2: C2 <- C2 - 2 C1; C3 <- C3 - 8 C1
    col_add(1, 0, -2)
    col_add(2, 0, -8)
    assert M == [[1, 0, 0], [0, -6, -12], [0, -2, 12], [0, -8, -12]]

    # Step 3: Swap R2 <-> R3, then R2 <- -R2
    row_swap(1, 2)
    row_neg(1)
    assert M == [[1, 0, 0], [0, 2, -12], [0, -6, -12], [0, -8, -12]]

    # Step 4: R3 <- R3 + 3 R2; R4 <- R4 + 4 R2
    row_add(2, 1, 3)
    row_add(3, 1, 4)
    assert M == [[1, 0, 0], [0, 2, -12], [0, 0, -48], [0, 0, -60]]

    # Step 5: C3 <- C3 + 6 C2
    col_add(2, 1, 6)
    assert M == [[1, 0, 0], [0, 2, 0], [0, 0, -48], [0, 0, -60]]

    # Step 6: R3 <- -R3, R4 <- -R4; R4 <- R4 - R3; Swap R3 <-> R4; R4 <- R4 - 4 R3
    row_neg(2)
    row_neg(3)
    row_add(3, 2, -1)
    row_swap(2, 3)
    row_add(3, 2, -4)

    D = [[1, 0, 0], [0, 2, 0], [0, 0, 12], [0, 0, 0]]
    assert M == D
    assert mat_mul(mat_mul(P, A), Q) == D

    det_P = det_int(P)
    det_Q = det_int(Q)
    assert det_P in (-1, 1) and det_Q in (-1, 1)
    P_inv = inv_unimodular(P)
    Q_inv = inv_unimodular(Q)

    print(f"  Smith Normal Form D = {D}")
    print(f"  P = {P} (det = {det_P})")
    print(f"  Q = {Q} (det = {det_Q})")

    # Independent check 1: Determinantal divisors (gcds of k x k minors of A)
    minors_1 = [abs(A[r][c]) for r in range(4) for c in range(3)]
    d1 = math.gcd(*minors_1)

    minors_2 = []
    for rows in itertools.combinations(range(4), 2):
        for cols in itertools.combinations(range(3), 2):
            sub = [[A[r][c] for c in cols] for r in rows]
            minors_2.append(abs(det_int(sub)))
    d2 = math.gcd(*minors_2)

    minors_3 = []
    for rows in itertools.combinations(range(4), 3):
        sub = [[A[r][c] for c in range(3)] for r in rows]
        minors_3.append(det_int(sub))
    d3 = math.gcd(*(abs(x) for x in minors_3))

    assert (d1, d2, d3) == (1, 2, 24)
    assert (d1, d2 // d1, d3 // d2) == (1, 2, 12)
    print(f"  3x3 minors = {minors_3}; determinantal divisors (d1, d2, d3) = {(d1, d2, d3)}")
    print(f"  Invariant factors = {(d1, d2 // d1, d3 // d2)}")

    # Independent check 2: Explicit homomorphism Phi: Z^4 -> Z/2Z (+) Z/12Z (+) Z
    def phi(v: Tuple[int, int, int, int]) -> Tuple[int, int, int]:
        pv = mat_vec(P, v)
        return (pv[1] % 2, pv[2] % 12, pv[3])

    # Check im(f) <= ker(Phi)
    for a, b, c in itertools.product(range(-4, 5), repeat=3):
        assert phi(f_map(a, b, c)) == (0, 0, 0)

    # Check surjectivity of Phi
    assert phi(tuple(P_inv[i][1] for i in range(4))) == (1, 0, 0)
    assert phi(tuple(P_inv[i][2] for i in range(4))) == (0, 1, 0)
    assert phi(tuple(P_inv[i][3] for i in range(4))) == (0, 0, 1)

    # Check ker(Phi) == im(f) on a full lattice box [-4, 4]^4
    # Use the fact that v in im(f) iff pv = (x, 2y, 12z, 0), giving unique preimage Q*(x,y,z)
    in_ker_count = 0
    for v in itertools.product(range(-4, 5), repeat=4):
        in_ker = (phi(v) == (0, 0, 0))
        pv = mat_vec(P, v)
        if in_ker:
            in_ker_count += 1
            pre = mat_vec(Q, (pv[0], pv[1] // 2, pv[2] // 12))
            assert f_map(*pre) == v
        else:
            # Verify no rational solution to A*x = v is integral
            # Since P*A*Q = D, A*x = v iff D*(Q^{-1}x) = P*v.
            # If pv[3] != 0, no rational solution at all; otherwise Q^{-1}x = (pv0, pv1/2, pv2/12) not in Z^3.
            assert pv[3] != 0 or pv[1] % 2 != 0 or pv[2] % 12 != 0
    print(f"  Verified ker(Phi) == im(f) on all 9^4 = {9**4} vectors in [-4,4]^4 ({in_ker_count} in im(f))")

    # Independent check 3: Direct torsion subgroup check WITHOUT using P or Q
    # A primitive integer vector orthogonal to all 3 columns of A is given by signed 3x3 minors:
    # det(rows 1,2,3) = 48, -det(rows 0,2,3) = -120, det(rows 0,1,3) = -24, -det(rows 0,1,2) = 96
    # Wait: cofactor expansion along an extra column gives orthogonal vector w:
    w_raw = (minors_3[3], -minors_3[2], minors_3[1], -minors_3[0])
    g_w = math.gcd(*(abs(x) for x in w_raw))
    w = tuple(x // g_w for x in w_raw)
    # Check w . col_j == 0 for all j
    for j in range(3):
        assert sum(w[i] * A[i][j] for i in range(4)) == 0
    print(f"  Primitive normal vector to im(f)_Q: w = {w}")

    # Notice w = (2, -5, -1, 4) (up to sign), so w[2] = +-1!
    # Thus W cap Z^4 = {v in Z^4 : w . v = 0} has a direct Z-basis without using P, Q:
    # solve v2 = -(w0*v0 + w1*v1 + w3*v3)/w2!
    assert abs(w[2]) == 1
    s = -w[2]  # so v2 = s * (w0*v0 + w1*v1 + w3*v3)
    basis_W = [
        (1, 0, s * w[0], 0),
        (0, 1, s * w[1], 0),
        (0, 0, s * w[3], 1),
    ]
    for u in basis_W:
        assert sum(w[i] * u[i] for i in range(4)) == 0

    # Express each column of A in basis_W (simply read off coordinates 0, 1, 3!)
    B = [[A[0][j], A[1][j], A[3][j]] for j in range(3)]  # columns are coords of A[:,j] in basis_W
    # Verify reconstruction
    for j in range(3):
        rec = tuple(
            B[j][0] * basis_W[0][i] + B[j][1] * basis_W[1][i] + B[j][2] * basis_W[2][i]
            for i in range(4)
        )
        assert rec == tuple(A[i][j] for i in range(4))

    # Wait: columns of B_mat are B[0], B[1], B[2]
    B_mat = [[B[j][i] for j in range(3)] for i in range(3)]
    det_B = abs(det_int(B_mat))
    assert det_B == 24
    print(f"  Direct index [W cap Z^4 : im(f)] = |det(B)| = {det_B}")

    # Enumerate exact quotient Z^3 / B_mat(Z^3) by reducing modulo 24*Z^3 (since 24*I = B * adj(B))
    # Compute HNF of columns of B_mat (i.e. rows of B) to get canonical coset representatives
    # Compute row HNF of B (3x3) directly (self-contained)
    def hnf_rows_local(rows: List[List[int]], d: int) -> List[Tuple[int, ...]]:
        mat = [list(r) for r in rows if any(x != 0 for x in r)]
        m = len(mat)
        piv_row = 0
        for col in range(d):
            while True:
                nz = [i for i in range(piv_row, m) if mat[i][col] != 0]
                if not nz:
                    break
                best = min(nz, key=lambda i: abs(mat[i][col]))
                mat[piv_row], mat[best] = mat[best], mat[piv_row]
                if mat[piv_row][col] < 0:
                    mat[piv_row] = [-x for x in mat[piv_row]]
                piv = mat[piv_row][col]
                changed = False
                for i in range(piv_row + 1, m):
                    if mat[i][col] != 0:
                        q = mat[i][col] // piv
                        for c in range(col, d):
                            mat[i][c] -= q * mat[piv_row][c]
                        if mat[i][col] != 0:
                            changed = True
                if not changed:
                    for i in range(piv_row):
                        if mat[i][col] != 0:
                            q = mat[i][col] // piv
                            for c in range(col, d):
                                mat[i][c] -= q * mat[piv_row][c]
                    piv_row += 1
                    break
        return [tuple(r) for r in mat if any(x != 0 for x in r)]

    hnf_B = hnf_rows_local(B, 3)
    assert hnf_B[0][0] * hnf_B[1][1] * hnf_B[2][2] == 24

    def reduce_mod_B(vec: Tuple[int, int, int]) -> Tuple[int, int, int]:
        v = list(vec)
        for idx, row in enumerate(hnf_B):
            q = v[idx] // row[idx]
            for c in range(idx, 3):
                v[c] -= q * row[c]
        return tuple(v)

    elems = [
        (x, y, z)
        for x in range(hnf_B[0][0])
        for y in range(hnf_B[1][1])
        for z in range(hnf_B[2][2])
    ]
    assert len(elems) == 24

    def elem_order(e: Tuple[int, int, int]) -> int:
        cur = (0, 0, 0)
        for k in range(1, 25):
            cur = reduce_mod_B((cur[0] + e[0], cur[1] + e[1], cur[2] + e[2]))
            if cur == (0, 0, 0):
                return k
        raise AssertionError("Order > 24")

    torsion_orders = Counter(elem_order(e) for e in elems)

    # Compare against Z/2Z (+) Z/12Z and Z/2Z (+) Z/4Z (+) Z/3Z
    def model_orders(mods: Tuple[int, ...]) -> Counter:
        cnt = Counter()
        for tup in itertools.product(*(range(m) for m in mods)):
            ord_t = 1
            for val, m in zip(tup, mods):
                o = m // math.gcd(val, m)
                ord_t = math.lcm(ord_t, o)
            cnt[ord_t] += 1
        return cnt

    assert torsion_orders == model_orders((2, 12))
    assert torsion_orders == model_orders((2, 4, 3))
    assert torsion_orders != model_orders((24,))
    assert torsion_orders != model_orders((2, 2, 6))
    print(f"  Direct torsion element order distribution: {dict(sorted(torsion_orders.items()))}")
    print("  Matches Z/2Z (+) Z/12Z ~= Z/2Z (+) Z/4Z (+) Z/3Z (rules out Z/24Z and Z/2Z^2 (+) Z/6Z).")


# =============================================================================
# Part (b) verification
# =============================================================================

def v_p_int(n: int, p: int) -> int:
    assert n != 0
    k = 0
    m = abs(n)
    while m % p == 0:
        m //= p
        k += 1
    return k


def in_R(x: Fraction, p: int) -> bool:
    return x.denominator % p != 0


def phi_R(x: Fraction, p: int) -> int:
    assert x != 0 and in_R(x, p)
    return v_p_int(x.numerator, p)


def divmod_R(a: Fraction, b: Fraction, p: int) -> Tuple[Fraction, Fraction]:
    """Exact division algorithm from our proof on R = Z_(p)."""
    assert in_R(a, p) and in_R(b, p) and b != 0
    if a == 0:
        return Fraction(0), Fraction(0)
    if phi_R(a, p) >= phi_R(b, p):
        q = a / b  # = p^{n-m} * u * v^{-1}
        assert in_R(q, p)
        return q, Fraction(0)
    else:
        return Fraction(0), a


def euclid_gcd_R(a: Fraction, b: Fraction, p: int) -> Tuple[Fraction, Fraction, Fraction]:
    """Extended Euclidean algorithm in R returning (g, x, y) with x*a + y*b = g."""
    r0, r1 = a, b
    s0, s1 = Fraction(1), Fraction(0)
    t0, t1 = Fraction(0), Fraction(1)
    while r1 != 0:
        q, r2 = divmod_R(r0, r1, p)
        r0, r1 = r1, r2
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    return r0, s0, t0


def verify_part_b() -> None:
    print("\n=== Part (b) Verification ===")
    for p in (2, 3, 5, 7, 11):
        # Generate a diverse sample of elements of R = Z_(p)
        denoms = [r for r in range(-12, 13) if r != 0 and math.gcd(p, r) == 1]
        nums = list(range(-18, 19))
        # Take a representative subset (all combinations of small num/denom plus powers of p)
        sample_set = {Fraction(0), Fraction(1), Fraction(-1)}
        for q in range(-10, 11):
            for r in denoms[:8]:
                sample_set.add(Fraction(q, r))
        for e in range(4):
            for s in (-5, -2, -1, 1, 2, 3):
                if math.gcd(p, s) == 1:
                    for r in (1, 2, 3, 5, 7, 11):
                        if math.gcd(p, r) == 1:
                            sample_set.add(Fraction(s * (p ** e), r))
        sample = sorted(sample_set)
        nonzero = [x for x in sample if x != 0]

        # 1. Subring checks
        assert in_R(Fraction(0), p) and in_R(Fraction(1), p)
        for x in sample[:40]:
            for y in sample[:40]:
                assert in_R(x + y, p) and in_R(x - y, p) and in_R(x * y, p)

        # 2. Well-definedness of phi across unreduced representations q/r with gcd(p, r)=1
        for x in nonzero[:50]:
            n0 = phi_R(x, p)
            # Check x = p^n0 * u with u in R^x
            u = x / Fraction(p ** n0)
            assert in_R(u, p) and in_R(1 / u, p)
            # Multiply num and denom by integers k coprime to p
            for k in (-7, -3, -2, 2, 3, 5, 7, 11):
                if math.gcd(p, k) == 1:
                    q_unred = x.numerator * k
                    r_unred = x.denominator * k
                    assert math.gcd(p, r_unred) == 1
                    assert v_p_int(q_unred, p) == n0

        # 3. Axiom 1: phi(a*b) = phi(a) + phi(b) >= phi(a)
        for a in nonzero[:45]:
            for b in nonzero[:45]:
                pa = phi_R(a, p)
                pb = phi_R(b, p)
                pab = phi_R(a * b, p)
                assert pab == pa + pb and pa <= pab

        # 4. Axiom 2: division algorithm
        div_pairs = 0
        for a in sample[:45]:
            for b in nonzero[:45]:
                q, r = divmod_R(a, b, p)
                assert in_R(q, p) and in_R(r, p)
                assert a == q * b + r
                assert r == 0 or phi_R(r, p) < phi_R(b, p)
                div_pairs += 1

        # 5. Extended Euclidean algorithm & Bezout identity
        for a in nonzero[:20]:
            for b in nonzero[:20]:
                g, x, y = euclid_gcd_R(a, b, p)
                assert in_R(g, p) and in_R(x, p) and in_R(y, p)
                assert x * a + y * b == g
                assert phi_R(g, p) == min(phi_R(a, p), phi_R(b, p))
                assert in_R(a / g, p) and in_R(b / g, p)

        print(f"  [PASS p={p:2d}] sample={len(sample)}, verified {div_pairs} division pairs + well-definedness + Axiom 1 + Bezout.")
    print("ALL CHECKS PASSED.")


def main() -> None:
    verify_part_a()
    verify_part_b()


if __name__ == "__main__":
    main()
