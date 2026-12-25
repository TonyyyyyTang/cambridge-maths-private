#!/usr/bin/env python3
"""Independent pure-Python verification for IB/2006/P3/q12H (Stereographic projection)."""

import cmath
import math
import random

EPS = 1e-10


def pi(X, Y, Z):
    """Stereographic projection from North Pole N=(0,0,1) onto equatorial plane Z=0."""
    if abs(1.0 - Z) < 1e-14:
        return None  # represents infinity
    return complex(X / (1.0 - Z), Y / (1.0 - Z))


def pi_inv(z):
    """Inverse stereographic projection C_infty -> S^2."""
    if z is None:
        return (0.0, 0.0, 1.0)
    r2 = z.real * z.real + z.imag * z.imag
    denom = r2 + 1.0
    return (2.0 * z.real / denom, 2.0 * z.imag / denom, (r2 - 1.0) / denom)


def antipodal_C(z):
    """Antipodal map on C_infty: w = -1 / conj(z)."""
    if z is None:
        return 0.0j
    if abs(z) < 1e-14:
        return None
    return -1.0 / z.conjugate()


def mat2_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat2_adj(A):
    return (
        (A[0][0].conjugate(), A[1][0].conjugate()),
        (A[0][1].conjugate(), A[1][1].conjugate()),
    )


def vec_to_herm(X, Y, Z):
    """Map (X,Y,Z) to traceless Hermitian matrix [[Z, X+iY], [X-iY, -Z]]."""
    return (
        (complex(Z, 0.0), complex(X, Y)),
        (complex(X, -Y), complex(-Z, 0.0)),
    )


def herm_to_vec(M):
    Z = M[0][0].real
    X = M[0][1].real
    Y = M[0][1].imag
    # Sanity check Hermitian and traceless
    assert abs(M[0][0].imag) < EPS
    assert abs(M[1][1] + M[0][0]) < EPS
    assert abs(M[1][0] - M[0][1].conjugate()) < EPS
    return (X, Y, Z)


def su2_to_so3(a, b):
    """Return 3x3 real rotation matrix R corresponding to A = [[a, b], [-conj(b), conj(a)]]."""
    A = ((a, b), (-b.conjugate(), a.conjugate()))
    A_star = mat2_adj(A)
    cols = []
    for e in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)):
        M = vec_to_herm(*e)
        M_rot = mat2_mul(mat2_mul(A, M), A_star)
        cols.append(herm_to_vec(M_rot))
    # cols[j] is image of e_j, so R[i][j] = cols[j][i]
    R = [[cols[j][i] for j in range(3)] for i in range(3)]
    return R


def apply_mat3(R, v):
    return tuple(sum(R[i][j] * v[j] for j in range(3)) for i in range(3))


def det3(R):
    return (
        R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1])
        - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0])
        + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0])
    )


def mobius_su2(a, b, z):
    """Apply z -> (a z + b) / (-conj(b) z + conj(a)) on C_infty."""
    c = -b.conjugate()
    d = a.conjugate()
    if z is None:
        if abs(c) < 1e-14:
            return None
        return a / c
    denom = c * z + d
    if abs(denom) < 1e-14:
        return None
    return (a * z + b) / denom


def random_unit_sphere_point(rng):
    while True:
        x, y, z = rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)
        n = math.sqrt(x * x + y * y + z * z)
        if n > 1e-6:
            return (x / n, y / n, z / n)


def test_stereographic_bijection(rng):
    # Special points
    assert pi(0.0, 0.0, 1.0) is None
    assert pi_inv(None) == (0.0, 0.0, 1.0)
    assert abs(pi(0.0, 0.0, -1.0) - 0.0) < EPS
    assert all(abs(a - b) < EPS for a, b in zip(pi_inv(0.0j), (0.0, 0.0, -1.0)))

    # Equator <-> S^1
    for k in range(36):
        theta = 2.0 * math.pi * k / 36.0
        P = (math.cos(theta), math.sin(theta), 0.0)
        z = pi(*P)
        assert abs(z - cmath.exp(1j * theta)) < EPS
        P2 = pi_inv(z)
        assert all(abs(a - b) < EPS for a, b in zip(P, P2))

    # Random points
    for _ in range(500):
        z = complex(rng.uniform(-10, 10), rng.uniform(-10, 10))
        X, Y, Z = pi_inv(z)
        assert abs(X * X + Y * Y + Z * Z - 1.0) < EPS
        assert Z < 1.0
        assert abs(pi(X, Y, Z) - z) < EPS

        P = random_unit_sphere_point(rng)
        if abs(1.0 - P[2]) > 1e-6:
            w = pi(*P)
            P2 = pi_inv(w)
            assert all(abs(a - b) < EPS for a, b in zip(P, P2))
    print("[PASS] Stereographic projection and inverse bijection (500 random + special points)")


def test_antipodal(rng):
    # Special poles 0 <-> inf
    assert antipodal_C(0.0j) is None
    assert antipodal_C(None) == 0.0j
    assert pi_inv(antipodal_C(0.0j)) == tuple(-c for c in pi_inv(0.0j))
    assert pi_inv(antipodal_C(None)) == tuple(-c for c in pi_inv(None))

    for _ in range(500):
        P = random_unit_sphere_point(rng)
        if abs(abs(P[2]) - 1.0) < 1e-4:
            continue
        z = pi(*P)
        w = pi(-P[0], -P[1], -P[2])
        assert abs(w - antipodal_C(z)) < EPS
        Q = pi_inv(antipodal_C(z))
        assert all(abs(a + b) < EPS for a, b in zip(P, Q))
    print("[PASS] Antipodal characterization w = -1/conj(z) (500 random + poles)")


def test_so3_psu2(rng):
    for _ in range(100):
        raw = [rng.gauss(0, 1) for _ in range(4)]
        norm = math.sqrt(sum(v * v for v in raw))
        a = complex(raw[0] / norm, raw[1] / norm)
        b = complex(raw[2] / norm, raw[3] / norm)
        assert abs(abs(a) ** 2 + abs(b) ** 2 - 1.0) < EPS

        R = su2_to_so3(a, b)
        # Check R^T R = I and det(R) = +1
        for i in range(3):
            for j in range(3):
                dot = sum(R[k][i] * R[k][j] for k in range(3))
                assert abs(dot - (1.0 if i == j else 0.0)) < EPS
        assert abs(det3(R) - 1.0) < EPS

        # Check pi(R(pi_inv(z))) == mobius_su2(a, b, z)
        for _ in range(20):
            z = complex(rng.uniform(-5, 5), rng.uniform(-5, 5))
            P = pi_inv(z)
            RP = apply_mat3(R, P)
            lhs = pi(*RP)
            rhs = mobius_su2(a, b, z)
            if lhs is None or rhs is None:
                assert lhs is None and rhs is None
            else:
                assert abs(lhs - rhs) < EPS

            # Also verify commutation with antipodal map
            t_ant = mobius_su2(a, b, antipodal_C(z))
            ant_t = antipodal_C(rhs)
            if t_ant is None or ant_t is None:
                assert t_ant is None and ant_t is None
            else:
                assert abs(t_ant - ant_t) < EPS

        # Check infinity and pole
        RN = apply_mat3(R, (0.0, 0.0, 1.0))
        lhs_inf = pi(*RN)
        rhs_inf = mobius_su2(a, b, None)
        if lhs_inf is None or rhs_inf is None:
            assert lhs_inf is None and rhs_inf is None
        else:
            assert abs(lhs_inf - rhs_inf) < EPS
    print("[PASS] SO(3) <-> PSU(2) correspondence (100 random SU(2) matrices)")


def test_circles_to_sphere_circles(rng):
    for _ in range(200):
        c1 = rng.uniform(-5, 5)
        c2 = rng.uniform(-5, 5)
        r = rng.uniform(0.05, 5.0)
        c = complex(c1, c2)
        k = c1 * c1 + c2 * c2 - r * r

        # Plane: 2 c1 X + 2 c2 Y + (k - 1) Z = k + 1
        alpha, beta, gamma, delta = 2.0 * c1, 2.0 * c2, k - 1.0, k + 1.0
        n2 = alpha * alpha + beta * beta + gamma * gamma
        # Identity ||n||^2 - delta^2 == 4 r^2
        assert abs((n2 - delta * delta) - 4.0 * r * r) < EPS * max(1.0, n2)
        assert n2 > delta * delta
        # North pole N=(0,0,1) not on plane: gamma - delta == -2 != 0
        assert abs((gamma - delta) - (-2.0)) < EPS

        d_origin = abs(delta) / math.sqrt(n2)
        assert d_origin < 1.0
        rho = math.sqrt(1.0 - d_origin * d_origin)
        assert abs(rho - 2.0 * r / math.sqrt(n2)) < EPS

        # Centre of spherical circle in R^3
        centre3 = (delta * alpha / n2, delta * beta / n2, delta * gamma / n2)

        # Sample points on C and verify they map onto Pi \cap S^2 at distance rho from centre3
        for m in range(24):
            theta = 2.0 * math.pi * m / 24.0
            z = c + r * cmath.exp(1j * theta)
            X, Y, Z = pi_inv(z)
            assert abs(alpha * X + beta * Y + gamma * Z - delta) < EPS * max(1.0, abs(delta))
            dist = math.sqrt((X - centre3[0]) ** 2 + (Y - centre3[1]) ** 2 + (Z - centre3[2]) ** 2)
            assert abs(dist - rho) < EPS

        # Conversely, sample points on Pi \cap S^2 and check they map to C
        # Build orthonormal basis (u, v) orthogonal to n
        n_unit = (alpha / math.sqrt(n2), beta / math.sqrt(n2), gamma / math.sqrt(n2))
        ref = (1.0, 0.0, 0.0) if abs(n_unit[0]) < 0.9 else (0.0, 1.0, 0.0)
        # u = ref x n_unit normalized
        ux = ref[1] * n_unit[2] - ref[2] * n_unit[1]
        uy = ref[2] * n_unit[0] - ref[0] * n_unit[2]
        uz = ref[0] * n_unit[1] - ref[1] * n_unit[0]
        un = math.sqrt(ux * ux + uy * uy + uz * uz)
        u = (ux / un, uy / un, uz / un)
        # v = n_unit x u
        v = (
            n_unit[1] * u[2] - n_unit[2] * u[1],
            n_unit[2] * u[0] - n_unit[0] * u[2],
            n_unit[0] * u[1] - n_unit[1] * u[0],
        )
        for m in range(24):
            phi = 2.0 * math.pi * m / 24.0
            P = tuple(centre3[i] + rho * (math.cos(phi) * u[i] + math.sin(phi) * v[i]) for i in range(3))
            assert abs(sum(x * x for x in P) - 1.0) < EPS
            z = pi(*P)
            assert z is not None
            assert abs(abs(z - c) - r) < EPS * max(1.0, r)
    print("[PASS] Circle in C <-> circle on S^2 with exact plane equation (200 random circles)")


def circle_s1_intersections(c, r):
    """Return list of intersection points of |z - c| = r with |z| = 1 (assuming C != S^1)."""
    # |z|^2 = 1 and |z|^2 - 2 Re(conj(c) z) + |c|^2 - r^2 = 0
    # => Re(conj(c) z) = (1 + |c|^2 - r^2) / 2
    if abs(c) < 1e-14:
        return []  # concentric with S^1 and different radius
    rhs = (1.0 + abs(c) ** 2 - r * r) / (2.0 * abs(c))
    if abs(rhs) > 1.0 + 1e-12:
        return []
    if abs(rhs) > 1.0:
        rhs = math.copysign(1.0, rhs)
    u0 = c / abs(c)
    if abs(abs(rhs) - 1.0) < 1e-12:
        return [rhs * u0]
    s = math.sqrt(1.0 - rhs * rhs)
    return [u0 * complex(rhs, s), u0 * complex(rhs, -s)]


def test_great_circle_iff(rng):
    # Direction (=>): random great circles (not equator, not through N)
    for _ in range(200):
        nx, ny, nz = random_unit_sphere_point(rng)
        if abs(nz) < 0.05 or math.hypot(nx, ny) < 0.05:
            continue
        # Plane nx X + ny Y + nz Z = 0 => projected circle has centre c = (-nx/nz, -ny/nz), r = 1/|nz|
        c = complex(-nx / nz, -ny / nz)
        r = 1.0 / abs(nz)
        k = abs(c) ** 2 - r * r
        assert abs(k - (-1.0)) < EPS

        # Verify points on great circle project to C
        pts = circle_s1_intersections(c, r)
        assert len(pts) == 2
        u1, u2 = pts
        assert abs(abs(u1) - 1.0) < EPS and abs(abs(u2) - 1.0) < EPS
        assert abs(u1 + u2) < EPS  # one is negative of the other!
        # Also verify exact formula u = +/- i c / |c|
        expected = 1j * c / abs(c)
        assert min(abs(u1 - expected), abs(u1 + expected)) < EPS

    # Direction (<=): random circles meeting S^1 at {u, -u}
    for _ in range(200):
        phi = rng.uniform(0, 2 * math.pi)
        u = cmath.exp(1j * phi)
        t = rng.uniform(0.1, 5.0) * rng.choice([-1.0, 1.0])
        c = t * 1j * u  # centre on perpendicular bisector of {u, -u}, != 0
        r = math.sqrt(t * t + 1.0)
        assert abs(abs(u - c) - r) < EPS
        assert abs(abs(-u - c) - r) < EPS

        k = abs(c) ** 2 - r * r
        assert abs(k - (-1.0)) < EPS
        delta = k + 1.0
        assert abs(delta) < EPS  # plane passes through origin -> great circle!

        # Verify radius on S^2 is 1 and antipodal points lie on pi_inv(C)
        for m in range(16):
            th = 2.0 * math.pi * m / 16.0
            z = c + r * cmath.exp(1j * th)
            P = pi_inv(z)
            # Check -P projects back onto C!
            w = pi(-P[0], -P[1], -P[2])
            assert w is not None
            assert abs(abs(w - c) - r) < EPS * max(1.0, r)

        # Also test PSU(2) rotation proof: send u -> inf and -u -> 0
        # Map T(z) = (a z + b) / (-conj(b) z + conj(a)) with T(-u)=0 => b = a u,
        # and T(u)=inf => -conj(b) u + conj(a) = 0 => -conj(a) conj(u) u + conj(a) = 0 (automatic since |u|=1!)
        a = complex(1.0 / math.sqrt(2.0), 0.0)
        b = a * u
        assert abs(abs(a) ** 2 + abs(b) ** 2 - 1.0) < EPS
        assert mobius_su2(a, b, u) is None
        assert abs(mobius_su2(a, b, -u)) < EPS
        # Image of C \ {u} must lie on a straight line through 0!
        images = []
        for m in range(1, 20):
            th = 2.0 * math.pi * m / 20.0
            z = c + r * cmath.exp(1j * th)
            if abs(z - u) < 1e-4:
                continue
            w = mobius_su2(a, b, z)
            if w is not None and abs(w) > 1e-6:
                images.append(w)
        # All ratios w_i / w_0 must be real (collinear through 0)
        w0 = images[0]
        for w in images[1:]:
            ratio = w / w0
            assert abs(ratio.imag) < 1e-8 * max(1.0, abs(ratio))

    # Negative control: non-great circles do NOT meet S^1 in {u, -u}
    for _ in range(200):
        c = complex(rng.uniform(-4, 4), rng.uniform(-4, 4))
        r_great = math.sqrt(abs(c) ** 2 + 1.0)
        # Perturb radius away from r_great (and away from S^1)
        r = r_great * rng.choice([0.3, 0.7, 1.4, 2.1])
        if abs(c) < 1e-6 and abs(r - 1.0) < 1e-6:
            r = 1.5
        k = abs(c) ** 2 - r * r
        assert abs(k + 1.0) > 1e-4  # plane does not pass through origin
        pts = circle_s1_intersections(c, r)
        if len(pts) == 2:
            assert abs(pts[0] + pts[1]) > 1e-4  # NOT diametrically opposite!
    print("[PASS] Great circle iff C cap S^1 = {u, -u} (forward, converse, PSU(2) line check, negative control)")


def main():
    rng = random.Random(20060312)
    test_stereographic_bijection(rng)
    test_antipodal(rng)
    test_so3_psu2(rng)
    test_circles_to_sphere_circles(rng)
    test_great_circle_iff(rng)
    print("ALL CHECKS PASSED for IB/2006/P3/q12H.")


if __name__ == "__main__":
    main()
