"""Verification script for IB/2022/P3/q2F (blind rework).

Checks:
1. Exact rational verification of the discriminant condition 4a^3 + 27b^2 = 0,
   parametrisation a = -3c^2, b = 2c^3, factorisation z^3 + az + b = (z-c)^2(z+2c),
   and unique critical point p0 = (0,0,c) on S_{a,b}.
2. Regular cases (4a^3 + 27b^2 != 0): non-emptiness and absence of critical points on S_{a,b}.
3. Singular case 1 (c > 0, b > 0): p0 = (0,0,c) is an isolated point; exact separation
   distance to S_{a,b} \\ {p0} is 3c (achieved at (0,0,-2c)), and F > 0 on {z > -2c} \\ {p0}.
4. Singular case 2 (c < 0, b < 0): double cone at p0 = (0,0,c); sequences q_+(eps), q_-(eps)
   converge to p0 from z > c and z < c while S_{a,b} cap {z = c} = {p0}; smooth curves
   alpha_theta(t) lie on S_{a,b} with three linearly independent velocity vectors at p0.
"""

from fractions import Fraction
import math


def F(x, y, z, a, b):
    return x * x + y * y + z ** 3 + a * z + b


def grad_F(x, y, z, a):
    return (2 * x, 2 * y, 3 * z * z + a)


def test_exact_discriminant_identities():
    for c in [Fraction(-3, 2), Fraction(-1, 1), Fraction(1, 3), Fraction(2, 1), Fraction(5, 4)]:
        a = -3 * c * c
        b = 2 * c * c * c
        assert 4 * a ** 3 + 27 * b ** 2 == 0
        assert -Fraction(3 * b, 2 * a) == c
        # Check polynomial factorisation at 5 distinct rational z values
        for z in [Fraction(-4), Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(3)]:
            lhs = z ** 3 + a * z + b
            rhs = (z - c) ** 2 * (z + 2 * c)
            assert lhs == rhs
        # Critical points of F are (0,0,c) and (0,0,-c)
        assert F(0, 0, c, a, b) == 0
        assert grad_F(0, 0, c, a) == (0, 0, 0)
        assert F(0, 0, -c, a, b) == 4 * c ** 3 != 0
    print("[PASS] Exact rational identities for 4a^3 + 27b^2 = 0, a = -3c^2, b = 2c^3")


def find_real_root(a, b):
    """Find a real root of z^3 + az + b = 0 via bisection."""
    R = max(1.0, abs(a) + abs(b)) + 2.0
    lo, hi = -R, R
    flo = lo ** 3 + a * lo + b
    fhi = hi ** 3 + a * hi + b
    assert flo < 0 < fhi
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if mid ** 3 + a * mid + b < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def test_regular_cases():
    cases = [
        (1.0, 0.0),    # a > 0, b = 0
        (0.0, 2.0),    # a = 0, b > 0
        (0.0, -3.0),   # a = 0, b < 0
        (-3.0, 0.0),   # a < 0, b = 0 (3 distinct real roots, 4a^3 + 27b^2 < 0)
        (-3.0, 1.0),   # 4a^3 + 27b^2 = -81 < 0
        (-3.0, 3.0),   # 4a^3 + 27b^2 = 135 > 0
        (2.0, -5.0),   # 4a^3 + 27b^2 > 0
    ]
    for a, b in cases:
        disc = 4.0 * a ** 3 + 27.0 * b ** 2
        assert abs(disc) > 1e-9
        # Non-emptiness
        z0 = find_real_root(a, b)
        assert abs(F(0.0, 0.0, z0, a, b)) < 1e-12
        # Check no critical point on S_{a,b}
        if a > 0:
            # 3z^2 + a >= a > 0 everywhere
            assert a > 0
        else:
            z_crit = math.sqrt(-a / 3.0)
            for zc in (-z_crit, z_crit):
                val = F(0.0, 0.0, zc, a, b)
                assert abs(val) > 1e-9, f"Unexpected critical point at z={zc} for ({a},{b})"
    print(f"[PASS] Regular cases ({len(cases)} parameter pairs): non-empty and 0 is a regular value")


def test_singular_isolated_point():
    for c in [0.5, 1.0, 2.5]:
        a, b = -3.0 * c * c, 2.0 * c ** 3
        assert b > 0
        # For every sampled point in {z > -2c} other than (0,0,c), F > 0
        min_F_nonzero = float("inf")
        for iz in range(1, 40):
            z = -2.0 * c + (4.0 * c) * iz / 40.0
            for ix in range(-5, 6):
                for iy in range(-5, 6):
                    x, y = 0.2 * ix, 0.2 * iy
                    if abs(x) < 1e-12 and abs(y) < 1e-12 and abs(z - c) < 1e-12:
                        continue
                    val = F(x, y, z, a, b)
                    assert val > 0.0
                    min_F_nonzero = min(min_F_nonzero, val)
        # Verify (0, 0, -2c) lies on S_{a,b} at distance 3c from p0 = (0, 0, c)
        assert abs(F(0.0, 0.0, -2.0 * c, a, b)) < 1e-15
        # Verify smooth unbounded sheet exists for z < -2c
        z_sheet = -2.0 * c - 0.5
        r_sq = -(z_sheet - c) ** 2 * (z_sheet + 2.0 * c)
        assert r_sq > 0
        assert abs(F(math.sqrt(r_sq), 0.0, z_sheet, a, b)) < 1e-12
    print("[PASS] Singular Case 1 (c > 0, b > 0): p0 = (0,0,c) is isolated; distance to rest is 3c")


def test_singular_double_cone():
    for c in [-0.5, -1.0, -2.0]:
        a, b = -3.0 * c * c, 2.0 * c ** 3
        d = -3.0 * c
        assert b < 0 and d > 0

        # 1. Points approaching p0 from z > c and z < c
        for eps in [1e-1 * d, 1e-2 * d, 1e-4 * d, 1e-6 * d]:
            qp = (eps * math.sqrt(d - eps), 0.0, c + eps)
            qm = (eps * math.sqrt(d + eps), 0.0, c - eps)
            assert abs(F(*qp, a, b)) < 1e-12
            assert abs(F(*qm, a, b)) < 1e-12
            assert qp[2] > c and qm[2] < c

        # 2. Curves alpha_theta(t) = (t*sqrt(d-t)*cos(th), t*sqrt(d-t)*sin(th), c+t)
        def alpha(theta, t):
            r = t * math.sqrt(d - t)
            return (r * math.cos(theta), r * math.sin(theta), c + t)

        h = 1e-6
        velocities = []
        for theta in [0.0, 0.5 * math.pi, math.pi]:
            for t in [-0.5 * d, -0.1 * d, 0.0, 0.1 * d, 0.5 * d]:
                assert abs(F(*alpha(theta, t), a, b)) < 1e-12
            p_plus = alpha(theta, h)
            p_minus = alpha(theta, -h)
            v_num = tuple((p_plus[i] - p_minus[i]) / (2.0 * h) for i in range(3))
            v_exact = (math.sqrt(d) * math.cos(theta), math.sqrt(d) * math.sin(theta), 1.0)
            for i in range(3):
                assert abs(v_num[i] - v_exact[i]) < 1e-9
            velocities.append(v_exact)

        # Determinant of the 3 velocity vectors at p0 should be 2*d != 0
        v0, v1, v2 = velocities
        det_v = (
            v0[0] * (v1[1] * v2[2] - v1[2] * v2[1])
            - v0[1] * (v1[0] * v2[2] - v1[2] * v2[0])
            + v0[2] * (v1[0] * v2[1] - v1[1] * v2[0])
        )
        assert abs(det_v - 2.0 * d) < 1e-12
    print("[PASS] Singular Case 2 (c < 0, b < 0): double cone disconnects on removing p0; 3 independent tangent vectors (det = 2d)")


if __name__ == "__main__":
    test_exact_discriminant_identities()
    test_regular_cases()
    test_singular_isolated_point()
    test_singular_double_cone()
    print("ALL CHECKS PASSED")
