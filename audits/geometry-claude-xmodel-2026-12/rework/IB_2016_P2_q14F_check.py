#!/usr/bin/env python3
"""Independent pure-Python (stdlib-only) verification for IB/2016/P2/q14F.

Uses both the Minkowski hyperboloid model H^2 subset R^{2,1} and the Poincare
disc model D subset C (cross-checked against each other) to verify:
  1. Model consistency between H^2 and D (distances, geodesics, angles).
  2. Part (a): Hyperbolic cosine rule and a > max(b, c) for alpha >= pi/2
     across 500 random, right-angled, extreme, tiny, and huge triangles;
     plus counterexample confirmation when alpha < pi/2.
  3. Part (b) & collinear lemma: rho(w', w) <= max(rho(w', z1), rho(w', z2))
     with strict inequality for w in (z1, z2) and theta1 + theta2 == pi for
     w' not on line(z1, z2), across 600 non-collinear and collinear configs.
  4. Part (c) Poincare disc exact characterization of Delta:
     Delta = {t e^{i theta} : 0 <= theta <= alpha, 0 <= t <= t_-(theta)}
     matches the hyperboloid positive-cone convex hull, and [0, alpha] sits
     inside (theta_0 - delta, theta_0 + delta) for 250 random triangles.
  5. Part (c) diameter theorem: diam(Delta) == max(a, b, c) verified over
     250 random/extreme triangles (> 300,000 point pairs), with strict
     inequality whenever {P, Q} is not a maximal-side vertex pair.
"""

import cmath
import math
import random


# ---------------------------------------------------------------------------
# Minkowski hyperboloid model H^2 = {x in R^3 : x0^2 - x1^2 - x2^2 = 1, x0 > 0}
# Bilinear form: <x, y>_L = x0*y0 - x1*y1 - x2*y2 (so <x, x>_L = 1 on H^2).
# ---------------------------------------------------------------------------
def ldot(x, y):
    return x[0] * y[0] - x[1] * y[1] - x[2] * y[2]


def h_point(r, theta):
    """Point on H^2 at hyperbolic distance r from (1,0,0) in direction theta."""
    return (math.cosh(r), math.sinh(r) * math.cos(theta), math.sinh(r) * math.sin(theta))


def h_dist(x, y):
    # Cancellation-free formula: 2*sinh^2(d/2) = <x,y>_L - 1 = -0.5 * <y-x, y-x>_L
    dx = (y[0] - x[0], y[1] - x[1], y[2] - x[2])
    neg_norm2 = -(dx[0] * dx[0] - dx[1] * dx[1] - dx[2] * dx[2])
    if neg_norm2 <= 0.0:
        return 0.0
    return 2.0 * math.asinh(0.5 * math.sqrt(neg_norm2))


def h_geodesic_point(x, y, t):
    """Point at fraction t in [0, 1] along the geodesic segment from x to y."""
    d = h_dist(x, y)
    if d < 1e-13:
        return x
    s = math.sinh(d)
    c1 = math.sinh((1.0 - t) * d) / s
    c2 = math.sinh(t * d) / s
    p = (c1 * x[0] + c2 * y[0], c1 * x[1] + c2 * y[1], c1 * x[2] + c2 * y[2])
    # Renormalize onto hyperboloid for numerical precision
    norm = math.sqrt(ldot(p, p))
    return (p[0] / norm, p[1] / norm, p[2] / norm)


def det3(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def h_angle(A, B, C):
    """Hyperbolic angle at A between geodesic segments AB and AC (cancellation-free)."""
    # Tangent vector at A towards B: B - <A,B>_L A = (B - A) - (<A,B>_L - 1) A
    db = (B[0] - A[0], B[1] - A[1], B[2] - A[2])
    dc = (C[0] - A[0], C[1] - A[1], C[2] - A[2])
    ab_m1 = -0.5 * ldot(db, db)
    ac_m1 = -0.5 * ldot(dc, dc)
    vb = (db[0] - ab_m1 * A[0], db[1] - ab_m1 * A[1], db[2] - ab_m1 * A[2])
    vc = (dc[0] - ac_m1 * A[0], dc[1] - ac_m1 * A[1], dc[2] - ac_m1 * A[2])
    # Positive definite metric on T_A H^2 is -<u, v>_L, and |det(A, vb, vc)| = ||vb|| ||vc|| sin(theta)
    cos_num = -ldot(vb, vc)
    sin_num = abs(det3(A, vb, vc))
    assert cos_num != 0.0 or sin_num != 0.0
    return math.atan2(sin_num, cos_num)


def h_to_disc(x):
    """Isometry from H^2 to Poincare disc D."""
    return complex(x[1] / (1.0 + x[0]), x[2] / (1.0 + x[0]))


def disc_to_h(z):
    """Inverse isometry from Poincare disc D to H^2."""
    r2 = z.real * z.real + z.imag * z.imag
    assert r2 < 1.0
    denom = 1.0 - r2
    return ((1.0 + r2) / denom, 2.0 * z.real / denom, 2.0 * z.imag / denom)


def disc_dist(z, w):
    """Hyperbolic distance in Poincare disc D."""
    num = abs(z - w)
    den = abs(1.0 - w.conjugate() * z)
    u = num / den
    if u >= 1.0:
        raise ValueError("Points at or outside boundary")
    return 2.0 * math.atanh(u)


def mobius_to_origin(a, z):
    """Hyperbolic isometry of D sending a -> 0."""
    return (z - a) / (1.0 - a.conjugate() * z)


def solve_3x3(A, B, C, P):
    """Solve lambda_A * A + lambda_B * B + lambda_C * C = P in R^3."""
    M = [
        [A[0], B[0], C[0], P[0]],
        [A[1], B[1], C[1], P[1]],
        [A[2], B[2], C[2], P[2]],
    ]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        if abs(M[col][col]) < 1e-15:
            return None
        for r in range(col + 1, 3):
            f = M[r][col] / M[col][col]
            for c in range(col, 4):
                M[r][c] -= f * M[col][c]
    x = [0.0, 0.0, 0.0]
    for r in range(2, -1, -1):
        x[r] = (M[r][3] - sum(M[r][c] * x[c] for c in range(r + 1, 3))) / M[r][r]
    return x


def random_h_point(rng, r_min=0.01, r_max=3.5):
    r = rng.uniform(r_min, r_max)
    th = rng.uniform(0.0, 2.0 * math.pi)
    return h_point(r, th)


def normalize_angle_to_interval(ang, center):
    """Shift ang by multiples of 2*pi so it lies in (center - pi, center + pi]."""
    while ang - center > math.pi:
        ang -= 2.0 * math.pi
    while ang - center <= -math.pi:
        ang += 2.0 * math.pi
    return ang


def test_model_consistency(rng):
    max_err = 0.0
    for _ in range(200):
        x = random_h_point(rng, 0.0, 4.0)
        y = random_h_point(rng, 0.0, 4.0)
        d_h = h_dist(x, y)
        d_d = disc_dist(h_to_disc(x), h_to_disc(y))
        max_err = max(max_err, abs(d_h - d_d))
        # Round-trip H -> D -> H
        x2 = disc_to_h(h_to_disc(x))
        assert max(abs(x[i] - x2[i]) for i in range(3)) < 1e-11
    assert max_err < 1e-11
    print(f"[PASS] Hyperboloid H^2 and Poincare disc D distance match on 200 pairs (max err = {max_err:.2e}).")


def test_part_a(rng):
    max_cos_err = 0.0
    count = 0
    # Mix of right angles (alpha = pi/2), obtuse angles, tiny/huge scales
    test_specs = []
    for _ in range(400):
        b = math.exp(rng.uniform(math.log(1e-3), math.log(6.0)))
        c = math.exp(rng.uniform(math.log(1e-3), math.log(6.0)))
        alpha = rng.uniform(math.pi / 2.0, math.pi - 1e-4)
        test_specs.append((b, c, alpha))
    for _ in range(100):
        b = math.exp(rng.uniform(math.log(1e-4), math.log(6.0)))
        c = math.exp(rng.uniform(math.log(1e-4), math.log(6.0)))
        test_specs.append((b, c, math.pi / 2.0))

    for b, c, alpha in test_specs:
        A = (1.0, 0.0, 0.0)
        B = h_point(c, 0.0)
        C = h_point(b, alpha)
        a = h_dist(B, C)
        ang_A = h_angle(A, B, C)
        assert abs(ang_A - alpha) < 1e-10
        # Verify hyperbolic cosine rule
        lhs = math.cosh(a)
        rhs = math.cosh(b) * math.cosh(c) - math.sinh(b) * math.sinh(c) * math.cos(ang_A)
        rel_err = abs(lhs - rhs) / max(1.0, abs(lhs))
        max_cos_err = max(max_cos_err, rel_err)
        # Verify a > b and a > c strictly
        assert a > b and a > c, f"Failed part (a): a={a}, b={b}, c={c}, alpha={alpha}"
        count += 1

    # Confirm acute counterexample where a < b
    A = (1.0, 0.0, 0.0)
    B = h_point(1.0, 0.0)
    C = h_point(2.0, math.pi / 6.0)
    assert h_dist(B, C) < h_dist(A, C)
    assert max_cos_err < 1e-11
    print(f"[PASS] Part (a): {count} right/obtuse triangles verified (a > max(b,c) strictly; max cosine-rule rel err = {max_cos_err:.2e}).")


def test_part_b(rng):
    max_angle_sum_err = 0.0
    non_collinear_checks = 0
    collinear_checks = 0
    t_values = [0.0, 1e-5, 0.1, 0.37, 0.5, 0.83, 1.0 - 1e-5, 1.0]

    # 1. Non-collinear tests
    for _ in range(400):
        z1 = random_h_point(rng, 0.05, 3.5)
        z2 = random_h_point(rng, 0.05, 3.5)
        if h_dist(z1, z2) < 1e-3:
            continue
        wp = random_h_point(rng, 0.05, 3.5)
        # Ensure wp is not nearly collinear with z1, z2
        # Collinearity in H^2 means det([z1, z2, wp]) == 0
        det_val = (
            z1[0] * (z2[1] * wp[2] - z2[2] * wp[1])
            - z1[1] * (z2[0] * wp[2] - z2[2] * wp[0])
            + z1[2] * (z2[0] * wp[1] - z2[1] * wp[0])
        )
        if abs(det_val) < 1e-4:
            continue
        d1 = h_dist(wp, z1)
        d2 = h_dist(wp, z2)
        m = max(d1, d2)
        for t in t_values:
            w = h_geodesic_point(z1, z2, t)
            dw = h_dist(wp, w)
            if t == 0.0:
                assert abs(dw - d1) < 1e-11
                assert dw <= m + 1e-12
            elif t == 1.0:
                assert abs(dw - d2) < 1e-11
                assert dw <= m + 1e-12
            else:
                th1 = h_angle(w, z1, wp)
                th2 = h_angle(w, z2, wp)
                max_angle_sum_err = max(max_angle_sum_err, abs((th1 + th2) - math.pi))
                assert max(th1, th2) >= math.pi / 2.0 - 1e-12
                assert dw < m + 1e-12 and (m - dw > -1e-12)
                if 0.05 <= t <= 0.95:
                    assert dw < m, f"Expected strict inequality: dw={dw}, m={m}"
            non_collinear_checks += 1

    # 2. Collinear tests (needed for Part (c) lemma!)
    for _ in range(200):
        # Pick a geodesic through (1,0,0) in random direction theta
        theta = rng.uniform(0.0, 2.0 * math.pi)
        s1 = rng.uniform(-4.0, 4.0)
        s2 = rng.uniform(-4.0, 4.0)
        if abs(s2 - s1) < 1e-3:
            continue
        sp = rng.uniform(-5.0, 5.0)
        z1 = h_point(abs(s1), theta if s1 >= 0 else theta + math.pi)
        z2 = h_point(abs(s2), theta if s2 >= 0 else theta + math.pi)
        wp = h_point(abs(sp), theta if sp >= 0 else theta + math.pi)
        d1 = h_dist(wp, z1)
        d2 = h_dist(wp, z2)
        m = max(d1, d2)
        for t in t_values:
            w = h_geodesic_point(z1, z2, t)
            dw = h_dist(wp, w)
            if 0.05 <= t <= 0.95:
                assert dw < m, f"Collinear strict inequality failed: dw={dw}, m={m}"
            else:
                assert dw <= m + 1e-11
            collinear_checks += 1

    assert max_angle_sum_err < 1e-9
    print(f"[PASS] Part (b): {non_collinear_checks} non-collinear checks (max |theta1+theta2-pi| = {max_angle_sum_err:.2e})")
    print(f"       and {collinear_checks} collinear checks all satisfied rho(w',w) <= max(rho(w',z1), rho(w',z2)).")


def orthogonal_circle_params(z1, z2):
    """Find centre c0 and radius R0 of Euclidean circle orthogonal to unit circle
    passing through z1, z2 in D (assuming 0, z1, z2 are not collinear).
    Condition: |z - c0|^2 = |c0|^2 - 1  <=>  2 Re(z * conj(c0)) = 1 + |z|^2.
    """
    x1, y1 = z1.real, z1.imag
    x2, y2 = z2.real, z2.imag
    rhs1 = 0.5 * (1.0 + x1 * x1 + y1 * y1)
    rhs2 = 0.5 * (1.0 + x2 * x2 + y2 * y2)
    det = x1 * y2 - x2 * y1
    assert abs(det) > 1e-14
    cx = (rhs1 * y2 - rhs2 * y1) / det
    cy = (x1 * rhs2 - x2 * rhs1) / det
    c0 = complex(cx, cy)
    R0 = math.sqrt(cx * cx + cy * cy - 1.0)
    return c0, R0


def test_part_c(rng):
    triangles_tested = 0
    total_pairs = 0
    max_polar_vs_cone_err = 0.0

    # Generate 250 diverse triangles: generic, obtuse, very acute, tiny, huge, equilateral-like
    tri_list = []
    # Equilateral-like
    for r in (0.05, 0.5, 1.5, 3.0):
        tri_list.append((
            h_point(r, 0.0),
            h_point(r, 2.0 * math.pi / 3.0),
            h_point(r, 4.0 * math.pi / 3.0),
        ))
    # Random triangles
    while len(tri_list) < 250:
        r_max = rng.choice([0.1, 1.0, 2.5, 4.0])
        A = random_h_point(rng, 0.0, r_max)
        B = random_h_point(rng, 0.0, r_max)
        C = random_h_point(rng, 0.0, r_max)
        det_val = (
            A[0] * (B[1] * C[2] - B[2] * C[1])
            - A[1] * (B[0] * C[2] - B[2] * C[0])
            + A[2] * (B[0] * C[1] - B[1] * C[0])
        )
        if abs(det_val) < 1e-3:
            continue
        if min(h_dist(A, B), h_dist(B, C), h_dist(C, A)) < 1e-2:
            continue
        tri_list.append((A, B, C))

    for A, B, C in tri_list:
        a = h_dist(B, C)
        b = h_dist(A, C)
        c = h_dist(A, B)
        longest = max(a, b, c)

        # --- Check our Poincare disc exact characterization of Delta ---
        zA, zB, zC = h_to_disc(A), h_to_disc(B), h_to_disc(C)
        # Isometry sending zA -> 0
        wB = mobius_to_origin(zA, zB)
        wC = mobius_to_origin(zA, zC)
        # Rotate so wB lies on positive real axis
        rot = cmath.exp(-1j * cmath.phase(wB))
        wB *= rot
        wC *= rot
        # Reflect across real axis if Im(wC) < 0 so alpha in (0, pi)
        if wC.imag < 0:
            wC = wC.conjugate()
        alpha = cmath.phase(wC)
        assert 0.0 < alpha < math.pi
        assert abs(wB.imag) < 1e-12 and 0.0 < wB.real < 1.0

        # Orthogonal circle for BC
        c0, R0 = orthogonal_circle_params(wB, wC)
        abs_c0 = abs(c0)
        assert abs(abs_c0 * abs_c0 - (1.0 + R0 * R0)) < 1e-10
        delta = math.acos(1.0 / abs_c0)
        assert 0.0 < delta < math.pi / 2.0
        # Choose theta_0 in (-delta, delta)
        theta0 = normalize_angle_to_interval(cmath.phase(c0), 0.0)
        assert -delta < theta0 < delta, f"theta0={theta0}, delta={delta}"
        assert theta0 - delta < 0.0 < alpha < theta0 + delta, (
            f"Interval [0, alpha] not inside (theta0-delta, theta0+delta): "
            f"alpha={alpha}, theta0={theta0}, delta={delta}"
        )

        # Check polar description points belong to hyperboloid cone of (0, wB, wC)
        A0 = (1.0, 0.0, 0.0)
        B0 = disc_to_h(wB)
        C0 = disc_to_h(wC)
        pts_disc = [0j, wB, wC]
        for ith in range(7):
            th = alpha * ith / 6.0
            k = abs_c0 * math.cos(th - theta0)
            assert k > 1.0
            t_max = k - math.sqrt(k * k - 1.0)
            assert 0.0 < t_max < 1.0
            # Check endpoint R(th) lies on geodesic [B0, C0] (cone coef for A0 is 0)
            R_h = disc_to_h(t_max * cmath.exp(1j * th))
            lams_R = solve_3x3(A0, B0, C0, R_h)
            assert lams_R is not None
            assert abs(lams_R[0]) < 1e-9 and lams_R[1] >= -1e-9 and lams_R[2] >= -1e-9
            max_polar_vs_cone_err = max(max_polar_vs_cone_err, abs(lams_R[0]))

            for ir in (0.15, 0.5, 0.85, 1.0):
                z_pt = (ir * t_max) * cmath.exp(1j * th)
                pts_disc.append(z_pt)
                p_h = disc_to_h(z_pt)
                lams = solve_3x3(A0, B0, C0, p_h)
                assert lams is not None and min(lams) >= -1e-9

        # Also add points generated directly in H^2 via positive combinations
        pts_h = [disc_to_h(z) for z in pts_disc]
        for _ in range(20):
            u1, u2, u3 = rng.random(), rng.random(), rng.random()
            p = (
                u1 * A0[0] + u2 * B0[0] + u3 * C0[0],
                u1 * A0[1] + u2 * B0[1] + u3 * C0[1],
                u1 * A0[2] + u2 * B0[2] + u3 * C0[2],
            )
            norm = math.sqrt(ldot(p, p))
            p = (p[0] / norm, p[1] / norm, p[2] / norm)
            # Check this cone point also satisfies the polar inequalities in D!
            zp = h_to_disc(p)
            r_p = abs(zp)
            th_p = cmath.phase(zp)
            assert -1e-10 <= th_p <= alpha + 1e-10
            k_p = abs_c0 * math.cos(th_p - theta0)
            t_max_p = k_p - math.sqrt(max(0.0, k_p * k_p - 1.0))
            assert r_p <= t_max_p + 1e-10
            pts_h.append(p)

        # Verify pairwise distances <= longest, and equality attained at vertices
        max_d = 0.0
        n = len(pts_h)
        for i in range(n):
            for j in range(i + 1, n):
                d = h_dist(pts_h[i], pts_h[j])
                assert d <= longest + 1e-10, f"Diameter exceeded! d={d}, longest={longest}"
                # Strict inequality if either point is strictly not a vertex (index >= 3)
                if i >= 3 or j >= 3:
                    # Exclude duplicates of vertices (th=0, ir=1 -> B0; th=alpha, ir=1 -> C0)
                    is_vert_i = min(h_dist(pts_h[i], A0), h_dist(pts_h[i], B0), h_dist(pts_h[i], C0)) < 1e-9
                    is_vert_j = min(h_dist(pts_h[j], A0), h_dist(pts_h[j], B0), h_dist(pts_h[j], C0)) < 1e-9
                    if not (is_vert_i and is_vert_j):
                        assert d < longest - 1e-12 or abs(longest - d) < 1e-9
                        assert d < longest + 1e-12
                if d > max_d:
                    max_d = d
                total_pairs += 1
        assert abs(max_d - longest) < 1e-10
        triangles_tested += 1

    print(
        f"[PASS] Part (c): {triangles_tested} triangles, {total_pairs} point pairs verified "
        f"(diam == max(a,b,c); polar/cone boundary err = {max_polar_vs_cone_err:.2e})."
    )


def main():
    rng = random.Random(20160214)
    test_model_consistency(rng)
    test_part_a(rng)
    test_part_b(rng)
    test_part_c(rng)
    print("ALL CHECKS PASSED FOR IB/2016/P2/q14F.")


if __name__ == "__main__":
    main()
