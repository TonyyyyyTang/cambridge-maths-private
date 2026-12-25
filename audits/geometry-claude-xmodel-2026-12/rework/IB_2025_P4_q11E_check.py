#!/usr/bin/env python3
"""Pure-Python independent verification for IB/2025/P4/q11E.

Verifies:
1. Cayley transform isometry Phi_1(z) = (z - i)/(z + i) and alternative
   Phi_2(z) = (i*z + 1)/(z + i) between (h, g_h) and (D, g_disc).
2. Explicit SU(1,1) matrices M_1 and M_2 corresponding to g in SL_2(R),
   checking det(M)=1, M^* J M = J, Phi_k(g.z) = M_k.Phi_k(z), and
   conjugation between conventions.
3. Ideal triangle area = pi, singly-ideal triangle area = pi - alpha - beta,
   and general finite triangle area = pi - (alpha + beta + gamma) across
   acute, right, obtuse (each angle), and near-degenerate triangles.
4. Transitivity of SL_2(R) on positively oriented triangles T^+(alpha, beta, gamma)
   for 0, 1, 2, and 3 ideal vertices, by explicitly reconstructing g in SL_2(R)
   between randomly transformed copies.
5. Orientation obstruction when alpha, beta, gamma are pairwise distinct:
   constructs explicit T^+ and T^- = rho(T^+) (both finite and singly-ideal),
   verifies identical angles and areas, opposite signed orientation invariant,
   and proves the unique Mobius map sending vertices to vertices does not lie
   in PSL_2(R). Also verifies transitivity DOES hold for isosceles triangles.
"""

import cmath
import math
import random


# --- Complex 2x2 matrix / Mobius helpers ---

def mat_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat_det(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def mat_conj_T(A):
    return (
        (A[0][0].conjugate(), A[1][0].conjugate()),
        (A[0][1].conjugate(), A[1][1].conjugate()),
    )


def mat_inv_det1(A):
    d = mat_det(A)
    assert abs(d - 1.0) < 1e-11, f"det={d}"
    return ((A[1][1], -A[0][1]), (-A[1][0], A[0][0]))


def mat_close(A, B, tol=1e-11):
    return all(abs(A[i][j] - B[i][j]) < tol for i in range(2) for j in range(2))


def mobius(A, z):
    a, b = A[0]
    c, d = A[1]
    if z is None:  # infinity
        if abs(c) < 1e-14:
            return None
        return a / c
    denom = c * z + d
    if abs(denom) < 1e-14:
        return None
    return (a * z + b) / denom


def simpson(f, a, b, n=20000):
    assert n % 2 == 0
    h = (b - a) / n
    s = f(a) + f(b)
    for k in range(1, n):
        s += (4.0 if k % 2 == 1 else 2.0) * f(a + k * h)
    return s * h / 3.0


def adaptive_simpson(f, a, b, tol=1e-13, max_depth=30):
    def _rec(lo, hi, flo, fmid, fhi, whole, eps, depth):
        mid = 0.5 * (lo + hi)
        lmid = 0.5 * (lo + mid)
        rmid = 0.5 * (mid + hi)
        flmid = f(lmid)
        frmid = f(rmid)
        left = (mid - lo) * (flo + 4.0 * flmid + fmid) / 6.0
        right = (hi - mid) * (fmid + 4.0 * frmid + fhi) / 6.0
        delta = left + right - whole
        if depth <= 0 or abs(delta) <= 15.0 * eps:
            return left + right + delta / 15.0
        return (
            _rec(lo, mid, flo, flmid, fmid, left, 0.5 * eps, depth - 1)
            + _rec(mid, hi, fmid, frmid, fhi, right, 0.5 * eps, depth - 1)
        )

    fa, fb = f(a), f(b)
    fm = f(0.5 * (a + b))
    whole = (b - a) * (fa + 4.0 * fm + fb) / 6.0
    return _rec(a, b, fa, fm, fb, whole, tol, max_depth)


def random_sl2r(rng):
    th = rng.uniform(0, 2 * math.pi)
    t = rng.uniform(-2.0, 2.0)
    lam = math.exp(rng.uniform(-1.2, 1.2))
    R = ((math.cos(th), -math.sin(th)), (math.sin(th), math.cos(th)))
    N = ((1.0, t), (0.0, 1.0))
    A = ((lam, 0.0), (0.0, 1.0 / lam))
    return mat_mul(mat_mul(N, A), R)


# --- Part (a): Cayley transforms and SU(1,1) matrices ---

def phi1(z):
    return (z - 1j) / (z + 1j)


def phi1_inv(w):
    return 1j * (1.0 + w) / (1.0 - w)


def phi2(z):
    return (1j * z + 1.0) / (z + 1j)


def phi2_inv(w):
    return (w + 1j) / (1j * w + 1.0)


def phi1_deriv(z):
    return 2j / ((z + 1j) ** 2)


def phi2_deriv(z):
    return -2.0 / ((z + 1j) ** 2)


def g_to_disc_mat_conv1(g):
    (a, b), (c, d) = g
    alpha = 0.5 * complex(a + d, b - c)
    beta = 0.5 * complex(a - d, -(b + c))
    return ((alpha, beta), (beta.conjugate(), alpha.conjugate()))


def g_to_disc_mat_conv2(g):
    (a, b), (c, d) = g
    alpha = 0.5 * complex(a + d, b - c)
    beta = 0.5 * complex(b + c, a - d)
    return ((alpha, beta), (beta.conjugate(), alpha.conjugate()))


def test_part_a():
    print("=== Test Part (a): Cayley isometry and SU(1,1) matrix ===")
    rng = random.Random(20250411)
    J = ((1.0 + 0j, 0j), (0j, -1.0 + 0j))
    D_R = ((cmath.exp(1j * math.pi / 4.0), 0j), (0j, cmath.exp(-1j * math.pi / 4.0)))
    D_R_inv = ((cmath.exp(-1j * math.pi / 4.0), 0j), (0j, cmath.exp(1j * math.pi / 4.0)))

    # 1. Check Phi_1 and Phi_2 are bijective isometries h <-> D
    for _ in range(50):
        z = complex(rng.uniform(-5, 5), rng.uniform(0.05, 5))
        for phi, phi_inv, phi_d in [(phi1, phi1_inv, phi1_deriv), (phi2, phi2_inv, phi2_deriv)]:
            w = phi(z)
            assert abs(w) < 1.0
            assert abs(phi_inv(w) - z) < 1e-12
            # Exact analytic pullback check
            dw_dz_exact = phi_d(z)
            g_pullback_exact = 4.0 * (abs(dw_dz_exact) ** 2) / ((1.0 - abs(w) ** 2) ** 2)
            g_h = 1.0 / (z.imag ** 2)
            assert abs(g_pullback_exact - g_h) < 1e-12 * g_h
            # Also numerical central-difference derivative cross-check
            eps = 1e-6
            dw_dz_num = (phi(z + eps) - phi(z - eps)) / (2 * eps)
            assert abs(dw_dz_num - dw_dz_exact) < 1e-8 * abs(dw_dz_exact)

        # Also test random w in D -> h
        r = rng.uniform(0.0, 0.95)
        th = rng.uniform(0.0, 2 * math.pi)
        w0 = r * cmath.exp(1j * th)
        for phi, phi_inv in [(phi1, phi1_inv), (phi2, phi2_inv)]:
            z0 = phi_inv(w0)
            assert z0.imag > 0
            assert abs(phi(z0) - w0) < 1e-12

    print("PASS: Both Cayley transforms Phi_1 and Phi_2 are bijective isometries h <-> D.")

    # 2. Check SU(1,1) matrix formulas for random SL_2(R) matrices
    for _ in range(50):
        g = random_sl2r(rng)
        M1 = g_to_disc_mat_conv1(g)
        M2 = g_to_disc_mat_conv2(g)

        for M, phi in [(M1, phi1), (M2, phi2)]:
            # det(M) == 1
            assert abs(mat_det(M) - 1.0) < 1e-12
            # M^* J M == J  (SU(1,1) membership)
            assert mat_close(mat_mul(mat_mul(mat_conj_T(M), J), M), J)
            # Conjugacy Phi(g.z) == M.Phi(z)
            for _ in range(5):
                z = complex(rng.uniform(-4, 4), rng.uniform(0.1, 4))
                lhs = phi(mobius(g, z))
                rhs = mobius(M, phi(z))
                assert abs(lhs - rhs) < 1e-12

        # Check M2 = D_R M1 D_R^-1
        assert mat_close(M2, mat_mul(mat_mul(D_R, M1), D_R_inv))

    # Specific sanity checks (identity, rotation around i, dilation, translation)
    g_rot = ((math.cos(0.7), -math.sin(0.7)), (math.sin(0.7), math.cos(0.7)))
    M_rot = g_to_disc_mat_conv1(g_rot)
    assert abs(M_rot[0][0] - cmath.exp(-0.7j)) < 1e-13 and abs(M_rot[0][1]) < 1e-13
    print("PASS: 50 random SL_2(R) matrices verified for M_1, M_2 in SU(1,1) and conjugacy.")


# --- Part (b): Canonical triangles, areas, transitivity, and orientation obstruction ---

def canonical_finite_triangle(alpha, beta, gamma):
    """Build canonical positively-oriented triangle T^+(alpha, beta, gamma)
    with A = i, B = i*y0 (0 < y0 < 1), C = xC + i*yC (xC > 0).
    """
    assert alpha > 0 and beta > 0 and gamma > 0 and alpha + beta + gamma < math.pi
    cosh_L = (math.cos(gamma) + math.cos(alpha) * math.cos(beta)) / (math.sin(alpha) * math.sin(beta))
    assert cosh_L > 1.0, f"cosh_L={cosh_L} <= 1"
    L = math.acosh(cosh_L)
    y0 = math.exp(-L)

    cA = -1.0 / math.tan(alpha)
    rA = 1.0 / math.sin(alpha)
    cB = y0 / math.tan(beta)
    rB = y0 / math.sin(beta)

    denom = 1.0 / math.tan(alpha) + y0 / math.tan(beta)
    assert denom > 0, f"Expected cot(alpha)+y0*cot(beta) > 0, got {denom}"
    xC = (1.0 - y0 * y0) / (2.0 * denom)
    assert xC > 0

    yC_sq = rA * rA - (xC - cA) ** 2
    yC_sq_check = rB * rB - (xC - cB) ** 2
    assert yC_sq > 0 and abs(yC_sq - yC_sq_check) < 1e-11
    yC = math.sqrt(yC_sq)

    A = 1j
    B = complex(0.0, y0)
    C = complex(xC, yC)
    return A, B, C, (cA, rA, cB, rB)


def verify_finite_triangle(alpha, beta, gamma, check_area=True):
    A, B, C, (cA, rA, cB, rB) = canonical_finite_triangle(alpha, beta, gamma)
    y0 = B.imag
    xC, yC = C.real, C.imag

    # Verify all three internal angles
    ang_A = math.acos(max(-1.0, min(1.0, -cA / rA)))
    ang_B = math.acos(max(-1.0, min(1.0, cB / rB)))
    ang_C = math.acos(max(-1.0, min(1.0, (yC * yC + (xC - cA) * (xC - cB)) / (rA * rB))))
    assert abs(ang_A - alpha) < 1e-11
    assert abs(ang_B - beta) < 1e-11
    assert abs(ang_C - gamma) < 1e-11

    if check_area:
        def integrand(x):
            f_AC = math.sqrt(max(0.0, rA * rA - (x - cA) ** 2))
            f_BC = math.sqrt(max(0.0, rB * rB - (x - cB) ** 2))
            return 1.0 / f_BC - 1.0 / f_AC

        area_num = adaptive_simpson(integrand, 0.0, xC, tol=1e-13)
        area_exact = math.pi - (alpha + beta + gamma)
        assert abs(area_num - area_exact) < 1e-11, f"Area err: {abs(area_num - area_exact)}"
        return area_num, area_exact
    return None, None


def test_areas():
    print("\n=== Test Part (b): Areas of ideal, singly-ideal, and finite triangles ===")
    # 1. Ideal triangle area via substitution x = cos(theta), theta in [0, pi]
    #    and directly int_{-1+eps}^{1-eps} dx/sqrt(1-x^2)
    eps = 1e-10
    ideal_partial = 2.0 * math.asin(1.0 - eps)
    assert abs(ideal_partial - math.pi) < 2e-4  # 2*sqrt(2*eps) ~ 2.8e-5
    # Exact change of variables int_0^pi 1 dtheta = pi via Simpson
    ideal_simpson = simpson(lambda th: 1.0, 0.0, math.pi, n=1000)
    assert abs(ideal_simpson - math.pi) < 1e-14
    print(f"PASS: Ideal triangle area = {ideal_simpson:.15f} (exact pi = {math.pi:.15f}).")

    # 2. Singly-ideal triangles (angles alpha, beta, 0)
    for alpha, beta in [(0.3, 0.7), (1.2, 0.5), (2.2, 0.4), (0.1, 2.5)]:
        th1 = math.pi - alpha
        th2 = beta
        num = simpson(lambda x: 1.0 / math.sqrt(1.0 - x * x), math.cos(th1), math.cos(th2), n=10000)
        exact = math.pi - alpha - beta
        assert abs(num - exact) < 1e-11, f"Singly-ideal mismatch: {num} vs {exact}"
    print("PASS: Singly-ideal triangle areas match pi - alpha - beta (< 1e-11).")

    # 3. Finite triangles across all regimes (acute, right, obtuse in alpha/beta/gamma)
    angle_sets = [
        ("acute", (math.pi / 6, math.pi / 4, math.pi / 3)),
        ("right_A", (math.pi / 2, math.pi / 6, math.pi / 5)),
        ("obtuse_A", (2.4, 0.3, 0.25)),       # tests q(t) > 0 regime!
        ("obtuse_B", (0.25, 2.5, 0.2)),
        ("obtuse_C", (0.3, 0.4, 2.2)),
        ("near_euclid", (1.0, 1.0, 1.1)),
        ("near_ideal", (0.08, 0.12, 0.15)),
    ]
    for label, (a, b, c) in angle_sets:
        num, exact = verify_finite_triangle(a, b, c, check_area=True)
        print(f"PASS: finite ({label:11s}) | num={num:.12f}, exact={exact:.12f}, err={abs(num-exact):.2e}")

    # 4. Also stress-test q(t) > 0 across 500 random obtuse-A triangles
    rng = random.Random(999)
    for _ in range(500):
        alpha = rng.uniform(math.pi / 2 + 1e-3, math.pi - 0.05)
        rem = math.pi - alpha
        beta = rng.uniform(1e-3, rem * 0.8)
        gamma = rng.uniform(1e-3, (rem - beta) * 0.95)
        verify_finite_triangle(alpha, beta, gamma, check_area=False)
    print("PASS: 500 random obtuse-alpha triangles satisfy cot(alpha)+y0*cot(beta)>0 and exact angles.")


def map_oriented_geodesic_to_downward_axis(P, Q):
    """Given distinct finite points P, Q in H, return M in SL_2(R) such that
    M(P) = i and M(Q) = i*y0 with 0 < y0 < 1.
    """
    if abs(P.real - Q.real) < 1e-12:
        M1 = ((1.0, -P.real), (0.0, 1.0))
    else:
        # Centre c on R of semicircle through P and Q:
        # |P - c|^2 = |Q - c|^2 => c = (|P|^2 - |Q|^2) / (2*(Re P - Re Q))
        c = (abs(P) ** 2 - abs(Q) ** 2) / (2.0 * (P.real - Q.real))
        r = abs(P - c)
        u, v = c - r, c + r
        s = math.sqrt(v - u)
        M1 = ((1.0 / s, -u / s), (-1.0 / s, v / s))

    P1 = mobius(M1, P)
    Q1 = mobius(M1, Q)
    assert abs(P1.real) < 1e-10 and abs(Q1.real) < 1e-10
    sy = math.sqrt(P1.imag)
    M2 = ((1.0 / sy, 0.0), (0.0, sy))
    M = mat_mul(M2, M1)
    Q2 = mobius(M, Q)
    if Q2.imag > 1.0:
        S = ((0.0, -1.0), (1.0, 0.0))  # z -> -1/z
        M = mat_mul(S, M)
    assert abs(mobius(M, P) - 1j) < 1e-10
    Q_final = mobius(M, Q)
    assert abs(Q_final.real) < 1e-10 and 0.0 < Q_final.imag < 1.0
    return M


def map_ideal_vertex_triangle_to_canonical(A, B, C):
    """Given positively oriented triangle (A, B, C) with C ideal (float or None for inf),
    return M in SL_2(R) mapping C -> inf and side AB onto |z|=1.
    """
    if C is None:
        M1 = ((1.0, 0.0), (0.0, 1.0))
    else:
        M1 = ((0.0, -1.0), (1.0, -C.real))  # z -> -1/(z - C)
    A1 = mobius(M1, A)
    B1 = mobius(M1, B)
    assert A1 is not None and B1 is not None
    # Semicircle through A1 and B1 (note A1, B1 may be on R or in H, with Re A1 < Re B1)
    assert A1.real < B1.real - 1e-10, f"Expected Re(A1) < Re(B1), got {A1}, {B1}"
    c = (abs(A1) ** 2 - abs(B1) ** 2) / (2.0 * (A1.real - B1.real))
    r = abs(A1 - c)
    sr = math.sqrt(r)
    M2 = ((1.0 / sr, -c / sr), (0.0, sr))
    return mat_mul(M2, M1)


def test_transitivity():
    print("\n=== Test Part (b): Transitivity of SL_2(R) on positively oriented triangles ===")
    rng = random.Random(20251225)

    # Case 3: all finite vertices
    alpha, beta, gamma = math.pi / 6, math.pi / 4, math.pi / 3
    A0, B0, C0, _ = canonical_finite_triangle(alpha, beta, gamma)
    for trial in range(10):
        g1 = random_sl2r(rng)
        g2 = random_sl2r(rng)
        T1 = tuple(mobius(g1, V) for V in (A0, B0, C0))
        T2 = tuple(mobius(g2, V) for V in (A0, B0, C0))
        H1 = map_oriented_geodesic_to_downward_axis(T1[0], T1[1])
        H2 = map_oriented_geodesic_to_downward_axis(T2[0], T2[1])
        # Both map to canonical (A0, B0, C0)!
        for V, V0 in zip(T1, (A0, B0, C0)):
            assert abs(mobius(H1, V) - V0) < 1e-9
        for V, V0 in zip(T2, (A0, B0, C0)):
            assert abs(mobius(H2, V) - V0) < 1e-9
        G12 = mat_mul(mat_inv_det1(H2), H1)
        assert abs(mat_det(G12) - 1.0) < 1e-11
        for V1, V2 in zip(T1, T2):
            assert abs(mobius(G12, V1) - V2) < 1e-9
    print("PASS: Finite triangles (10 random pairs): explicit SL_2(R) maps reconstructed.")

    # Cases 0, 1, 2: triangles with 3, 2, or 1 ideal vertex
    for label, a, b in [("3-ideal", 0.0, 0.0), ("2-ideal", math.pi / 5, 0.0), ("1-ideal", math.pi / 6, math.pi / 4)]:
        A0 = cmath.exp(1j * (math.pi - a))
        B0 = cmath.exp(1j * b)
        C0 = None  # infinity
        for _ in range(5):
            g1 = random_sl2r(rng)
            g2 = random_sl2r(rng)
            T1 = tuple(mobius(g1, V) for V in (A0, B0, C0))
            T2 = tuple(mobius(g2, V) for V in (A0, B0, C0))
            H1 = map_ideal_vertex_triangle_to_canonical(*T1)
            H2 = map_ideal_vertex_triangle_to_canonical(*T2)
            assert abs(mobius(H1, T1[0]) - A0) < 1e-9
            assert abs(mobius(H1, T1[1]) - B0) < 1e-9
            assert mobius(H1, T1[2]) is None
            G12 = mat_mul(mat_inv_det1(H2), H1)
            assert abs(mobius(G12, T1[0]) - T2[0]) < 1e-9
            assert abs(mobius(G12, T1[1]) - T2[1]) < 1e-9
            # Check T1[2] maps to T2[2]
            img_C = mobius(G12, T1[2])
            if T2[2] is None:
                assert img_C is None
            else:
                assert abs(img_C - T2[2]) < 1e-9
        print(f"PASS: {label} triangles (5 random pairs): explicit SL_2(R) maps reconstructed.")


def unique_mobius_3pts(z1, z2, z3, w1, w2, w3):
    """Return matrix M in GL_2(C) of the unique Mobius transformation sending
    (z1, z2, z3) -> (w1, w2, w3), for finite distinct complex numbers.
    """
    # Cross-ratio map sending (z1, z2, z3) -> (0, 1, inf):
    #   S(z) = ((z - z1)/(z - z3)) * ((z2 - z3)/(z2 - z1))
    def to_std(p1, p2, p3):
        return (
            (p2 - p3, -p1 * (p2 - p3)),
            (p2 - p1, -p3 * (p2 - p1)),
        )

    Sz = to_std(z1, z2, z3)
    Sw = to_std(w1, w2, w3)
    d = mat_det(Sw)
    Sw_inv = ((Sw[1][1] / d, -Sw[0][1] / d), (-Sw[1][0] / d, Sw[0][0] / d))
    M = mat_mul(Sw_inv, Sz)
    # Normalise determinant to 1
    s = cmath.sqrt(mat_det(M))
    return ((M[0][0] / s, M[0][1] / s), (M[1][0] / s, M[1][1] / s))


def test_orientation_obstruction():
    print("\n=== Test Part (b): Orientation obstruction vs isosceles symmetry ===")
    # 1. Finite scalene triangle: alpha = pi/6, beta = pi/4, gamma = pi/3
    alpha, beta, gamma = math.pi / 6, math.pi / 4, math.pi / 3
    A, B, C, (cA, rA, cB, rB) = canonical_finite_triangle(alpha, beta, gamma)
    # Reflect via rho(z) = -conj(z)
    A_p = -A.conjugate()  # = i
    B_p = -B.conjugate()  # = i*y0
    C_p = -C.conjugate()  # = -xC + i*yC

    # Check signed orientation invariant at B: Im(conj(v_BC) * v_BA)
    v_BA = 1j
    v_BC = complex(math.sin(beta), math.cos(beta))
    inv_plus = (v_BC.conjugate() * v_BA).imag
    v_BA_p = 1j
    v_BC_p = complex(-math.sin(beta), math.cos(beta))
    inv_minus = (v_BC_p.conjugate() * v_BA_p).imag
    assert abs(inv_plus - math.sin(beta)) < 1e-14
    assert abs(inv_minus + math.sin(beta)) < 1e-14
    print(
        f"Scalene finite triangle (pi/6, pi/4, pi/3): A=i, B={B.imag:.6f}i, C={C.real:.6f}+{C.imag:.6f}i\n"
        f"  Signed orientation at B: T^+ gives {inv_plus:+.6f}, T^- gives {inv_minus:+.6f} (+-sin(pi/4))"
    )

    # Compute the UNIQUE Mobius transformation in PSL_2(C) sending (A, B, C) -> (A', B', C')
    M = unique_mobius_3pts(A, B, C, A_p, B_p, C_p)
    assert abs(mobius(M, A) - A_p) < 1e-12
    assert abs(mobius(M, B) - B_p) < 1e-12
    assert abs(mobius(M, C) - C_p) < 1e-12
    # Check whether M can be scaled into SL_2(R) (i.e. all entries have same phase mod pi)
    # Since det(M) = 1, M is in SL_2(R) iff all entries are real (or all purely imaginary if det=-1, impossible since det=1)
    max_imag = max(abs(M[i][j].imag) for i in range(2) for j in range(2))
    # Also check where M sends the real axis R (e.g. z = 0)
    m0 = mobius(M, 0.0 + 0j)
    assert max_imag > 0.1 and abs(m0.imag) > 0.1
    print(
        f"  Unique PSL_2(C) map (A,B,C)->(A',B',C'): max|Im(entry)| = {max_imag:.6f} > 0, "
        f"M(0) = {m0.real:.6f}{m0.imag:+.6f}i (not in R) => NOT in PSL_2(R)!"
    )

    # 2. Singly-ideal scalene triangle: (pi/6, pi/4, 0)
    a2, b2 = math.pi / 6, math.pi / 4
    U = cmath.exp(1j * (math.pi - a2))
    V = cmath.exp(1j * b2)
    U_p = -U.conjugate()  # exp(i*a2)
    V_p = -V.conjugate()  # exp(i*(pi - b2))
    # Unique affine map z -> lam*z + mu fixing inf and sending U -> U_p, V -> V_p
    lam = (U_p - V_p) / (U - V)
    # Note U_p - V_p = cos(a2)+cos(b2) + i*(sin(a2)-sin(b2))
    #      U   - V   = -(cos(a2)+cos(b2)) + i*(sin(a2)-sin(b2))
    # Since a2 != b2, sin(a2)-sin(b2) != 0 so lam is non-real, AND Re(U_p-V_p)/Re(U-V) = -1 < 0
    assert abs(lam.imag) > 0.1
    assert (U_p.real - V_p.real) / (U.real - V.real) < 0
    print(
        f"Singly-ideal scalene triangle (pi/6, pi/4, 0): unique affine map fixing inf has "
        f"lam = {lam.real:.6f}{lam.imag:+.6f}i (not positive real) => NOT in PSL_2(R)!"
    )

    # 3. Isosceles triangle (pi/4, pi/6, pi/6): SL_2(R) DOES map T^+ onto T^- = rho(T^+)
    #    by sending (A, B, C) -> (A', C', B') which IS positively oriented!
    ai, bi, ci = math.pi / 4, math.pi / 6, math.pi / 6
    Ai, Bi, Ci, _ = canonical_finite_triangle(ai, bi, ci)
    Ai_p, Bi_p, Ci_p = -Ai.conjugate(), -Bi.conjugate(), -Ci.conjugate()
    # (Ai', Ci', Bi') has angles (pi/4, pi/6, pi/6) in ANTICLOCKWISE order!
    H_plus = map_oriented_geodesic_to_downward_axis(Ai, Bi)
    H_minus_swapped = map_oriented_geodesic_to_downward_axis(Ai_p, Ci_p)
    G_iso = mat_mul(mat_inv_det1(H_minus_swapped), H_plus)
    assert abs(mat_det(G_iso) - 1.0) < 1e-11
    assert abs(mobius(G_iso, Ai) - Ai_p) < 1e-10
    assert abs(mobius(G_iso, Bi) - Ci_p) < 1e-10
    assert abs(mobius(G_iso, Ci) - Bi_p) < 1e-10
    print("PASS: Isosceles triangle (pi/4, pi/6, pi/6): explicit g in SL_2(R) maps T^+ onto T^- (swapping B, C).")


if __name__ == "__main__":
    test_part_a()
    test_areas()
    test_transitivity()
    test_orientation_obstruction()
    print("\nALL CHECKS PASSED.")
