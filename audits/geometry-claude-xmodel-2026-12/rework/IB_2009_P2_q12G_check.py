#!/usr/bin/env python3
"""Independent pure-stdlib verification for IB/2009/P2/q12G."""

import cmath
import math
import random
from decimal import Decimal, getcontext

getcontext().prec = 60


def pi(p):
    """Stereographic projection S^2 \\ {N} -> C."""
    x, y, z = p
    return complex(x / (1.0 - z), y / (1.0 - z))


def pi_inv(w):
    """Inverse stereographic projection C -> S^2 \\ {N}."""
    r2 = w.real * w.real + w.imag * w.imag
    denom = r2 + 1.0
    return (2.0 * w.real / denom, 2.0 * w.imag / denom, (r2 - 1.0) / denom)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def norm(a):
    return math.sqrt(dot(a, a))


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def spherical_dist(p, q):
    c = max(-1.0, min(1.0, dot(p, q)))
    return math.acos(c)


def rodrigues_matrix(axis, theta):
    """3x3 rotation matrix R in SO(3) around unit axis by angle theta."""
    ux, uy, uz = (c / norm(axis) for c in axis)
    c = math.cos(theta)
    s = math.sin(theta)
    t = 1.0 - c
    return [
        [t * ux * ux + c, t * ux * uy - s * uz, t * ux * uz + s * uy],
        [t * ux * uy + s * uz, t * uy * uy + c, t * uy * uz - s * ux],
        [t * ux * uz - s * uy, t * uy * uz + s * ux, t * uz * uz + c],
    ]


def mat_vec(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(3)) for i in range(3))


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def test_stereographic_bijection_and_antipodal():
    rng = random.Random(20090212)
    max_err_inv = 0.0
    max_err_s2 = 0.0
    max_err_anti = 0.0
    for _ in range(200):
        # Random point on S^2 away from poles
        v = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        n = norm(v)
        p = tuple(c / n for c in v)
        if abs(abs(p[2]) - 1.0) < 1e-3:
            continue
        w = pi(p)
        p_back = pi_inv(w)
        max_err_inv = max(max_err_inv, norm(tuple(a - b for a, b in zip(p, p_back))))
        max_err_s2 = max(max_err_s2, abs(dot(p_back, p_back) - 1.0))

        # Antipodal check: p_w * conj(q_w) == -1
        q = tuple(-c for c in p)
        qw = pi(q)
        max_err_anti = max(max_err_anti, abs(w * qw.conjugate() + 1.0))

    assert max_err_inv < 1e-13, max_err_inv
    assert max_err_s2 < 1e-14, max_err_s2
    assert max_err_anti < 1e-13, max_err_anti
    print(
        f"[PASS] Bijection & antipodal p*conj(q)=-1: "
        f"max_inv_err={max_err_inv:.2e}, max_s2_err={max_err_s2:.2e}, max_anti_err={max_err_anti:.2e}"
    )


def test_conformality_high_precision():
    """Verify ds^2 = 4(du^2 + dv^2)/(1 + u^2 + v^2)^2 in 60-digit Decimal."""
    def pi_inv_dec(u, v):
        r2 = u * u + v * v
        d = r2 + Decimal(1)
        return (Decimal(2) * u / d, Decimal(2) * v / d, (r2 - Decimal(1)) / d)

    pts = [
        (Decimal("0"), Decimal("0")),
        (Decimal("0.7"), Decimal("-1.3")),
        (Decimal("2.5"), Decimal("0.4")),
        (Decimal("-3.1"), Decimal("4.2")),
    ]
    h = Decimal("1e-20")
    max_err = Decimal(0)
    for u, v in pts:
        # Central differences for partial derivatives of pi_inv
        pu = tuple((a - b) / (Decimal(2) * h) for a, b in zip(pi_inv_dec(u + h, v), pi_inv_dec(u - h, v)))
        pv = tuple((a - b) / (Decimal(2) * h) for a, b in zip(pi_inv_dec(u, v + h), pi_inv_dec(u, v - h)))
        E = sum(a * a for a in pu)
        F = sum(a * b for a, b in zip(pu, pv))
        G = sum(a * a for a in pv)
        expected = Decimal(4) / (Decimal(1) + u * u + v * v) ** 2
        max_err = max(max_err, abs(E - expected), abs(F), abs(G - expected))

    assert max_err < Decimal("1e-35"), max_err
    print(f"[PASS] Conformality metric pullback ds^2 = 4|dw|^2/(1+|w|^2)^2: max_err={max_err:.2e}")


def test_spherical_triangle_and_lines():
    """Check Girard's theorem (angle sum > pi) and line preimage criterion."""
    # Example 1: Octant spherical triangle (1,0,0), (0,1,0), (0,0,-1)
    # All three angles are pi/2, area = pi/2, sum = 3pi/2 > pi
    A, B, C = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, -1.0)
    # Normals to planes OAB, OBC, OCA (oriented inward)
    n_AB = cross(A, B)
    n_BC = cross(B, C)
    n_CA = cross(C, A)
    # Interior angles at A, B, C:
    ang_A = math.pi - math.acos(dot(n_CA, n_AB) / (norm(n_CA) * norm(n_AB)))
    ang_B = math.pi - math.acos(dot(n_AB, n_BC) / (norm(n_AB) * norm(n_BC)))
    ang_C = math.pi - math.acos(dot(n_BC, n_CA) / (norm(n_BC) * norm(n_CA)))
    assert abs((ang_A + ang_B + ang_C) - 1.5 * math.pi) < 1e-14
    # Image of edge AB (equator arc) is unit circle |w|=1 (not straight line!)
    mid_AB = (1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 0.0)
    wA, wB, wMid = pi(A), pi(B), pi(mid_AB)
    # Collinearity check of wA, wMid, wB:
    area_tri = abs((wB.real - wA.real) * (wMid.imag - wA.imag) - (wB.imag - wA.imag) * (wMid.real - wA.real)) / 2.0
    assert area_tri > 0.1  # Curved arc, not straight line!

    # Check preimage of line a*u + b*v = c in C lies in plane a*x + b*y + c*z = c on S^2,
    # which passes through origin (0,0,0) iff c = 0!
    rng = random.Random(42)
    for a, b, c in [(1.0, 2.0, 0.0), (1.0, -0.5, 1.5), (0.0, 1.0, -2.0)]:
        for _ in range(20):
            # pick point (u,v) on a*u + b*v = c
            if abs(b) > 1e-9:
                u = rng.uniform(-3, 3)
                v = (c - a * u) / b
            else:
                v = rng.uniform(-3, 3)
                u = (c - b * v) / a
            x, y, z = pi_inv(complex(u, v))
            # Plane equation: a*x + b*y + c*z - c == 0
            assert abs(a * x + b * y + c * z - c) < 1e-13
    print(f"[PASS] Spherical triangle angle sum = {(ang_A+ang_B+ang_C)/math.pi:.4f}*pi > pi; line preimage plane check OK")


def test_rotations_and_mobius_fixed_points():
    """Verify rotations R in SO(3) correspond to PSU(2) Mobius maps fixing antipodal p, q with p*conj(q)=-1."""
    rng = random.Random(999)
    max_mobius_err = 0.0
    max_fix_err = 0.0
    max_pq_err = 0.0

    for idx in range(50):
        axis = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        axis = tuple(c / norm(axis) for c in axis)
        if abs(abs(axis[2]) - 1.0) < 1e-2:
            continue
        theta = rng.uniform(0.2, 2.0 * math.pi - 0.2)
        R = rodrigues_matrix(axis, theta)
        assert abs(det3(R) - 1.0) < 1e-13

        # PSU(2) matrix corresponding to rotation by theta about unit axis (ux, uy, uz):
        # Note: verify exact sign with pi(R(pi_inv(w)))!
        # Let's determine alpha, beta from Cayley-Klein formula:
        # alpha = cos(theta/2) + i*uz*sin(theta/2), beta = (uy + i*ux)*sin(theta/2) or check sign
        ux, uy, uz = axis
        ct = math.cos(theta / 2.0)
        st = math.sin(theta / 2.0)
        a = complex(ct, uz * st)
        b = complex(uy * st, -ux * st)
        # Wait: check whether (a*w + b) / (-conj(b)*w + conj(a)) matches pi(R(pi_inv(w)))
        # Test sign at w=0: pi_inv(0) = (0,0,-1), R(0,0,-1) = (-R02, -R12, -R22)
        # Let's test both signs and assert exact formula:
        # With R_z(theta): ux=0, uy=0, uz=1 => R(x,y,z) = (x cos t - y sin t, x sin t + y cos t, z)
        # => pi(R(P)) = e^{i*theta} * w = (e^{i*t/2} w) / (e^{-i*t/2}) => a = cos(t/2) + i uz sin(t/2).
        # With R_x(theta): ux=1, uy=0, uz=0 => R(0,0,-1) = (0, sin t, -cos t)
        # => pi(0, sin t, -cos t) = (i sin t) / (1 + cos t) = i tan(t/2) = (i sin(t/2)) / cos(t/2)
        # => b = (uy + i ux) sin(t/2)? Let's check R_y(theta): R(0,0,-1) = (-sin t, 0, -cos t)
        # => pi(-sin t, 0, -cos t) = -tan(t/2) => b = (-uy + i ux) sin(t/2)!
        b = complex(-uy * st, ux * st)
        assert abs(abs(a) ** 2 + abs(b) ** 2 - 1.0) < 1e-14

        def T(w):
            return (a * w + b) / (-b.conjugate() * w + a.conjugate())

        for _ in range(10):
            w = complex(rng.uniform(-3, 3), rng.uniform(-3, 3))
            p_rot = mat_vec(R, pi_inv(w))
            if abs(p_rot[2] - 1.0) < 1e-4:
                continue
            w_rot = pi(p_rot)
            rel_err = abs(w_rot - T(w)) / max(1.0, abs(w_rot))
            max_mobius_err = max(max_mobius_err, rel_err)

        p_fix = pi(axis)
        q_fix = pi(tuple(-c for c in axis))
        max_fix_err = max(max_fix_err, abs(T(p_fix) - p_fix), abs(T(q_fix) - q_fix))
        max_pq_err = max(max_pq_err, abs(p_fix * q_fix.conjugate() + 1.0))

    # Also check z-axis rotation edge case: R_z(theta) -> w |-> e^{i theta} w fixing 0 and inf
    Rz = rodrigues_matrix((0.0, 0.0, 1.0), 1.23)
    w0 = 0.5 - 0.8j
    assert abs(pi(mat_vec(Rz, pi_inv(w0))) - cmath.exp(1.23j) * w0) < 1e-14

    assert max_mobius_err < 1e-12, max_mobius_err
    assert max_fix_err < 1e-12, max_fix_err
    assert max_pq_err < 1e-13, max_pq_err
    print(
        f"[PASS] SO(3) <-> PSU(2) fixed points p*conj(q)=-1: "
        f"max_mobius_err={max_mobius_err:.2e}, max_fix_err={max_fix_err:.2e}, max_pq_err={max_pq_err:.2e}"
    )


def test_counterexample_i():
    """Part (i): T(z) = (3z + 1)/(z + 3) fixes 1, -1 (1*(-1) = -1), not a rotation."""
    def T(z):
        return (3.0 * z + 1.0) / (z + 3.0)

    # Determinant check
    assert 3 * 3 - 1 * 1 == 8
    # Fixed points
    p, q = 1.0 + 0j, -1.0 + 0j
    assert abs(T(p) - p) < 1e-15
    assert abs(T(q) - q) < 1e-15
    assert abs(p * q.conjugate() + 1.0) < 1e-15

    # Antipodal pair (0, inf) mapped to (1/3, 3): product = +1 != -1
    t0 = T(0.0)
    t_inf = 3.0
    assert abs(t0 - 1.0 / 3.0) < 1e-15
    assert abs(t0 * t_inf.conjugate() - 1.0) < 1e-15
    P0 = pi_inv(t0)
    Pinf = pi_inv(t_inf)
    assert P0 == (0.6, 0.0, -0.8) or norm(tuple(a - b for a, b in zip(P0, (0.6, 0.0, -0.8)))) < 1e-15
    assert norm(tuple(a - b for a, b in zip(Pinf, (0.6, 0.0, 0.8)))) < 1e-15
    # Spherical distance distortion: d(S, (1,0,0)) = pi/2 vs d(P0, (1,0,0)) = arccos(3/5)
    d_before = spherical_dist((0.0, 0.0, -1.0), (1.0, 0.0, 0.0))
    d_after = spherical_dist(P0, (1.0, 0.0, 0.0))
    assert abs(d_before - math.pi / 2.0) < 1e-15
    assert abs(d_after - math.acos(0.6)) < 1e-15
    assert abs(d_before - d_after) > 0.5

    # Iteration T^n(0) -> 1
    z = 0.0 + 0j
    for n in range(1, 30):
        z = T(z)
        expected = (1.0 - 2.0 ** (-n)) / (1.0 + 2.0 ** (-n))
        assert abs(z - expected) < 1e-14
    assert abs(z - 1.0) < 1e-8

    # Derivative at fixed point z = 1 is 8 / (1+3)^2 = 1/2 != 1
    T_prime_1 = 8.0 / (1.0 + 3.0) ** 2
    assert abs(T_prime_1 - 0.5) < 1e-15
    print(
        f"[PASS] Part (i) T(z)=(3z+1)/(z+3): fixes 1,-1; T(0)=1/3, T(inf)=3 (prod=+1!= -1); "
        f"d_before={d_before:.4f}, d_after={d_after:.4f}; |T'(1)|={T_prime_1}"
    )


def test_counterexample_ii():
    """Part (ii): rho(x,y,z) = (x,-y,z) is a spherical isometry with conjugate w |-> conj(w), not Mobius."""
    def rho(p):
        return (p[0], -p[1], p[2])

    rng = random.Random(2009)
    max_dist_err = 0.0
    max_conj_err = 0.0
    for _ in range(100):
        v1 = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        v2 = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        p1 = tuple(c / norm(v1) for c in v1)
        p2 = tuple(c / norm(v2) for c in v2)
        max_dist_err = max(max_dist_err, abs(spherical_dist(p1, p2) - spherical_dist(rho(p1), rho(p2))))
        if abs(p1[2] - 1.0) > 1e-3:
            w = pi(p1)
            max_conj_err = max(max_conj_err, abs(pi(rho(p1)) - w.conjugate()))

    assert max_dist_err < 1e-14
    assert max_conj_err < 1e-14
    # Verify f(w) = conj(w) fixes 0, 1, inf, yet f(i) = -i != i
    assert (0j).conjugate() == 0j
    assert (1 + 0j).conjugate() == 1 + 0j
    assert (1j).conjugate() == -1j and (1j).conjugate() != 1j
    print(
        f"[PASS] Part (ii) rho(x,y,z)=(x,-y,z): spherical isometry (max_dist_err={max_dist_err:.2e}), "
        f"conjugate=conj(w) (max_err={max_conj_err:.2e}), fixes 0,1,inf but f(i)=-i!=i"
    )


if __name__ == "__main__":
    test_stereographic_bijection_and_antipodal()
    test_conformality_high_precision()
    test_spherical_triangle_and_lines()
    test_rotations_and_mobius_fixed_points()
    test_counterexample_i()
    test_counterexample_ii()
    print("ALL CHECKS PASSED FOR IB/2009/P2/q12G.")
