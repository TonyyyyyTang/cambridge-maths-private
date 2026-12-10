#!/usr/bin/env python3
"""Independent verification script for IB/2009/P2/q14D."""

import cmath
import math


def zeta1(z: complex, b: float) -> complex:
    return z + (b * b) / z


def dzeta1(z: complex, b: float) -> complex:
    return 1.0 - (b * b) / (z * z)


def d2zeta1(z: complex, b: float) -> complex:
    return 2.0 * (b * b) / (z ** 3)


def zeta2(z: complex, b: float) -> complex:
    return cmath.cosh(math.pi * z / b)


def dzeta2(z: complex, b: float) -> complex:
    return (math.pi / b) * cmath.sinh(math.pi * z / b)


def d2zeta2(z: complex, b: float) -> complex:
    return ((math.pi / b) ** 2) * cmath.cosh(math.pi * z / b)


def angle_diff(a: float, b: float) -> float:
    """Signed angle b - a reduced to (-pi, pi]."""
    d = (b - a) % (2.0 * math.pi)
    if d > math.pi:
        d -= 2.0 * math.pi
    return d


def check_angle_transform(func, z0: complex, alpha1: float, alpha2: float, expected_mult: int) -> None:
    eps = 1e-5 if expected_mult == 2 else 1e-6
    f0 = func(z0)
    d1 = func(z0 + eps * cmath.exp(1j * alpha1)) - f0
    d2 = func(z0 + eps * cmath.exp(1j * alpha2)) - f0
    orig_ang = angle_diff(alpha1, alpha2)
    img_ang = angle_diff(cmath.phase(d1), cmath.phase(d2))
    expected_ang = angle_diff(0.0, expected_mult * orig_ang)
    err = abs(angle_diff(expected_ang, img_ang))
    assert err < 1e-4, f"Angle test failed at z0={z0}: got {img_ang}, expected {expected_ang}, err={err}"


def check_cauchy_riemann(func, z0: complex, h: float = 1e-6) -> None:
    df_dx = (func(z0 + h) - func(z0 - h)) / (2.0 * h)
    df_dy = (func(z0 + 1j * h) - func(z0 - 1j * h)) / (2.0 * h)
    # Holomorphic iff df/dy = i * df/dx
    err = abs(df_dy - 1j * df_dx)
    assert err < 1e-7, f"Cauchy-Riemann failed at z0={z0}: err={err}"


def solve_quadratic(zeta: complex, b: float) -> tuple[complex, complex]:
    """Solve z^2 - zeta*z + b^2 = 0."""
    disc = cmath.sqrt(zeta * zeta - 4.0 * b * b)
    r1 = 0.5 * (zeta + disc)
    r2 = 0.5 * (zeta - disc)
    return r1, r2


def main() -> None:
    print("=== IB/2009/P2/q14D Verification ===")

    for b in [0.7, 1.0, 2.5]:
        # --- Part (i): zeta1(z) = z + b^2 / z ---
        # 1. Critical points z = +/- b -> zeta = +/- 2b
        for sgn in (+1, -1):
            zc = sgn * b
            assert abs(dzeta1(zc, b)) < 1e-14
            assert abs(d2zeta1(zc, b) - sgn * 2.0 / b) < 1e-13
            assert abs(zeta1(zc, b) - sgn * 2.0 * b) < 1e-14
            # Angle doubling at critical points
            check_angle_transform(lambda z, b=b: zeta1(z, b), zc, 0.1, 0.7, expected_mult=2)

        # 2. Conformality and Cauchy-Riemann at interior points of D1
        for z0 in [2.0 * b + 1.5j * b, -1.2 * b + 0.8j * b, 0.3 * b + 3.0j * b]:
            assert abs(z0) > b and z0.imag > 0
            assert abs(dzeta1(z0, b)) > 0
            check_cauchy_riemann(lambda z, b=b: zeta1(z, b), z0)
            check_angle_transform(lambda z, b=b: zeta1(z, b), z0, 0.2, 1.3, expected_mult=1)

        # 3. Forward mapping: D1 and D2 map into H = {Im zeta > 0}
        for r_mult in [1.01, 1.5, 3.0, 10.0]:
            for theta in [0.05, 0.7, math.pi / 2, 2.4, math.pi - 0.05]:
                z_d1 = (b * r_mult) * cmath.exp(1j * theta)
                assert zeta1(z_d1, b).imag > 0
                z_d2 = (b / r_mult) * cmath.exp(-1j * theta)
                assert zeta1(z_d2, b).imag > 0

        # 4. Bijectivity onto H: every zeta in H has unique root in D1 and unique root in D2
        h_samples = [
            0.0 + 0.01j, 0.0 + 1.0j, 0.0 + 5.0j,
            2.0 * b + 0.01j, -2.0 * b + 0.01j,
            b + 0.5j, -3.5 * b + 2.2j, 7.1 * b + 0.2j,
            -0.3 * b + 0.001j, 4.0 * b + 12.0j,
        ]
        for zeta in h_samples:
            r1, r2 = solve_quadratic(zeta, b)
            in_d1 = [r for r in (r1, r2) if abs(r) > b and r.imag > 0]
            in_d2 = [r for r in (r1, r2) if 0 < abs(r) < b and r.imag < 0]
            assert len(in_d1) == 1, f"Expected 1 root in D1 for zeta={zeta}, got {in_d1}"
            assert len(in_d2) == 1, f"Expected 1 root in D2 for zeta={zeta}, got {in_d2}"
            assert abs(zeta1(in_d1[0], b) - zeta) < 1e-12
            assert abs(zeta1(in_d2[0], b) - zeta) < 1e-12

        # 5. Boundary of D1 maps monotonically onto R
        xs_left = [-10.0 * b, -3.0 * b, -1.2 * b, -b]
        vals_left = [zeta1(x, b).real for x in xs_left]
        assert vals_left == sorted(vals_left) and abs(vals_left[-1] - (-2.0 * b)) < 1e-13
        thetas_arc = [math.pi, 2.2, math.pi / 2, 0.8, 0.0]
        vals_arc = [zeta1(b * cmath.exp(1j * t), b) for t in thetas_arc]
        assert all(abs(v.imag) < 1e-14 for v in vals_arc)
        reals_arc = [v.real for v in vals_arc]
        assert reals_arc == sorted(reals_arc) and abs(reals_arc[0] + 2 * b) < 1e-13 and abs(reals_arc[-1] - 2 * b) < 1e-13
        xs_right = [b, 1.2 * b, 3.0 * b, 10.0 * b]
        vals_right = [zeta1(x, b).real for x in xs_right]
        assert vals_right == sorted(vals_right) and abs(vals_right[0] - 2.0 * b) < 1e-13

        # --- Part (ii): zeta2(z) = cosh(pi * z / b) ---
        # 1. Critical points z = i*n*b -> zeta = (-1)^n
        for n in range(-3, 4):
            zc = 1j * n * b
            assert abs(dzeta2(zc, b)) < 1e-13
            expected_d2 = ((-1) ** n) * (math.pi / b) ** 2
            assert abs(d2zeta2(zc, b) - expected_d2) < 1e-12
            assert abs(zeta2(zc, b) - ((-1) ** n)) < 1e-13
            check_angle_transform(lambda z, b=b: zeta2(z, b), zc, 0.15, 0.85, expected_mult=2)

        # 2. Conformality and Cauchy-Riemann inside Omega = {x > 0, 0 < y < b}
        for z0 in [0.5 * b + 0.3j * b, 1.7 * b + 0.8j * b, 0.05 * b + 0.5j * b]:
            assert z0.real > 0 and 0 < z0.imag < b
            assert abs(dzeta2(z0, b)) > 0
            check_cauchy_riemann(lambda z, b=b: zeta2(z, b), z0)
            check_angle_transform(lambda z, b=b: zeta2(z, b), z0, 0.3, 1.4, expected_mult=1)

        # 3. Forward mapping & factorization via w = exp(pi*z/b)
        for x in [0.02 * b, 0.4 * b, 1.5 * b, 3.0 * b]:
            for y in [0.05 * b, 0.25 * b, 0.5 * b, 0.95 * b]:
                z = x + 1j * y
                w = cmath.exp(math.pi * z / b)
                assert abs(w) > 1.0 and w.imag > 0
                z2_val = zeta2(z, b)
                assert abs(z2_val - 0.5 * (w + 1.0 / w)) < 1e-13 * max(1.0, abs(z2_val))
                assert z2_val.imag > 0

        # 4. Bijectivity onto H: unique preimage in Omega for every zeta in H
        h_samples_2 = [
            0.0 + 0.01j, 0.0 + 1.0j, 0.0 + 8.0j,
            1.0 + 0.01j, -1.0 + 0.01j,
            0.5 + 0.3j, -2.5 + 1.7j, 6.0 + 0.2j,
            -0.2 + 0.001j, 3.0 + 10.0j,
        ]
        for zeta in h_samples_2:
            # Solve 0.5*(w + 1/w) = zeta => w^2 - 2*zeta*w + 1 = 0
            w1, w2 = solve_quadratic(2.0 * zeta, 1.0)
            in_w = [w for w in (w1, w2) if abs(w) > 1.0 and w.imag > 0]
            assert len(in_w) == 1
            w = in_w[0]
            z = (b / math.pi) * cmath.log(w)  # principal log has imag in (0, pi)
            assert z.real > 0 and 0 < z.imag < b
            assert abs(zeta2(z, b) - zeta) < 1e-12
            # Verify all other solutions +/- z + 2*i*k*b lie strictly outside Omega
            for sgn in (+1, -1):
                for k in range(-3, 4):
                    if sgn == 1 and k == 0:
                        continue
                    z_other = sgn * z + 2j * k * b
                    assert not (z_other.real > 0 and 0 < z_other.imag < b)

        # 5. Boundary of Omega maps monotonically onto R
        # Top ray y=b, x from +inf to 0 -> (-inf, -1]
        top_vals = [zeta2(x + 1j * b, b) for x in [3.0 * b, 1.0 * b, 0.3 * b, 0.0]]
        assert all(abs(v.imag) < 1e-13 * max(1.0, abs(v)) for v in top_vals)
        top_reals = [v.real for v in top_vals]
        assert top_reals == sorted(top_reals) and abs(top_reals[-1] + 1.0) < 1e-13
        # Vertical segment x=0, y from b down to 0 -> [-1, 1]
        vert_vals = [zeta2(1j * y, b) for y in [b, 0.75 * b, 0.5 * b, 0.25 * b, 0.0]]
        assert all(abs(v.imag) < 1e-13 for v in vert_vals)
        vert_reals = [v.real for v in vert_vals]
        assert vert_reals == sorted(vert_reals) and abs(vert_reals[0] + 1.0) < 1e-13 and abs(vert_reals[-1] - 1.0) < 1e-13
        # Bottom ray y=0, x from 0 to +inf -> [1, +inf)
        bot_vals = [zeta2(x, b) for x in [0.0, 0.3 * b, 1.0 * b, 3.0 * b]]
        assert all(abs(v.imag) < 1e-13 for v in bot_vals)
        bot_reals = [v.real for v in bot_vals]
        assert bot_reals == sorted(bot_reals) and abs(bot_reals[0] - 1.0) < 1e-13

    print("[PASS] Part (i): critical points z = +/-b <-> zeta = +/-2b, angle doubling verified")
    print("[PASS] Part (i): conformality, Cauchy-Riemann, and bijection D1 = {|z|>b, Im z > 0} -> H verified")
    print("[PASS] Part (i): alternate bijection D2 = {0<|z|<b, Im z < 0} -> H and boundary correspondence verified")
    print("[PASS] Part (ii): critical points z = i*n*b <-> zeta = (-1)^n, angle doubling verified")
    print("[PASS] Part (ii): conformality, Cauchy-Riemann, factorization via w=exp(pi*z/b), bijection Omega -> H verified")
    print("[PASS] Part (ii): boundary of Omega = {Re z > 0, 0 < Im z < b} maps monotonically onto R")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
