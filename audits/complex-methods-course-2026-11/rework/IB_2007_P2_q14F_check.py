#!/usr/bin/env python3
"""Independent verification for IB/2007/P2/q14F.

Verifies that f(z) = (sin z - i) / (sin z + i) maps the half-strip
Omega = {z = x + iy : -pi/2 < x < pi/2, y > 0} conformally and bijectively
onto the open unit disc D = {w : |w| < 1}.
"""

import cmath
import math


def f1(z: complex) -> complex:
    return cmath.sin(z)


def f2(zeta: complex) -> complex:
    return (zeta - 1j) / (zeta + 1j)


def f(z: complex) -> complex:
    return f2(f1(z))


def f_alt(z: complex) -> complex:
    e = cmath.exp(1j * z)
    return (e * e + 2 * e - 1) / (e * e - 2 * e - 1)


def f_prime(z: complex) -> complex:
    s = cmath.sin(z)
    return 2j * cmath.cos(z) / ((s + 1j) ** 2)


def f_inv(w: complex) -> complex:
    assert abs(w) < 1.0
    zeta = 1j * (1 + w) / (1 - w)
    u, v = zeta.real, zeta.imag
    assert v > 0.0, f"Expected Im(zeta) > 0, got {v}"
    # Unique positive root t = sinh^2(y) of u^2/(1+t) + v^2/t = 1
    b = u * u + v * v - 1.0
    t = 0.5 * (b + math.sqrt(b * b + 4.0 * v * v))
    assert t > 0.0
    y = math.asinh(math.sqrt(t))
    sin_x = u / math.cosh(y)
    # Clamp slightly for floating-point safety only after verifying |sin_x| < 1
    assert abs(sin_x) < 1.0 + 1e-14
    sin_x = max(-1.0, min(1.0, sin_x))
    x = math.asin(sin_x)
    return complex(x, y)


def test_forward_mapping() -> None:
    xs = [-1.5, -1.2, -0.7, -0.1, 0.0, 0.3, 0.9, 1.4, 1.55]
    ys = [1e-4, 0.05, 0.25, 0.8, 1.5, 3.0, 6.0]
    min_deriv = float("inf")
    max_abs_w = 0.0
    max_alt_err = 0.0
    max_deriv_err = 0.0
    max_cr_err = 0.0
    h = 1e-6

    for x in xs:
        for y in ys:
            z = complex(x, y)
            zeta = f1(z)
            assert zeta.imag > 0.0, f"sin({z}) not in H: {zeta}"
            w = f(z)
            assert abs(w) < 1.0, f"f({z}) not in D: {w}"
            max_abs_w = max(max_abs_w, abs(w))

            # Alternative exponential expression
            err_alt = abs(w - f_alt(z))
            max_alt_err = max(max_alt_err, err_alt)
            assert err_alt < 1e-12

            # Derivative non-zero and matches central difference
            fp = f_prime(z)
            min_deriv = min(min_deriv, abs(fp))
            assert abs(fp) > 0.0
            if y > 1e-3 and abs(x) < 1.56:
                fp_num = (f(z + h) - f(z - h)) / (2 * h)
                err_d = abs(fp - fp_num)
                max_deriv_err = max(max_deriv_err, err_d)
                assert err_d < 1e-7 * (1.0 + abs(fp))

                # Cauchy-Riemann check
                df_dx = (f(z + h) - f(z - h)) / (2 * h)
                df_dy = (f(z + 1j * h) - f(z - 1j * h)) / (2 * h)
                u_x, v_x = df_dx.real, df_dx.imag
                u_y, v_y = df_dy.real, df_dy.imag
                cr_err = max(abs(u_x - v_y), abs(u_y + v_x))
                max_cr_err = max(max_cr_err, cr_err)
                assert cr_err < 1e-7 * (1.0 + abs(fp))

    print(
        f"[PASS] Forward map on {len(xs)*len(ys)} grid points: "
        f"max|w|={max_abs_w:.6f} < 1, min|f'|={min_deriv:.3e}, "
        f"max_alt_err={max_alt_err:.2e}, max_deriv_err={max_deriv_err:.2e}, "
        f"max_CR_err={max_cr_err:.2e}"
    )


def test_bijectivity_and_inverse() -> None:
    radii = [0.0, 0.05, 0.25, 0.5, 0.8, 0.95, 0.995]
    angles = [2 * math.pi * k / 24 for k in range(24)]
    max_roundtrip_w = 0.0
    max_roundtrip_z = 0.0
    count = 0

    for r in radii:
        thetas = [0.0] if r == 0.0 else angles
        for theta in thetas:
            w = r * cmath.exp(1j * theta)
            z = f_inv(w)
            assert -math.pi / 2 < z.real < math.pi / 2, f"x out of range: {z}"
            assert z.imag > 0.0, f"y not positive: {z}"
            w2 = f(z)
            err_w = abs(w2 - w)
            max_roundtrip_w = max(max_roundtrip_w, err_w)
            assert err_w < 1e-11, f"Roundtrip w error {err_w} at w={w}"
            z2 = f_inv(w2)
            err_z = abs(z2 - z)
            max_roundtrip_z = max(max_roundtrip_z, err_z)
            assert err_z < 1e-10, f"Roundtrip z error {err_z} at w={w}"
            count += 1

    # Check special point f(i * asinh(1)) = 0
    z0 = 1j * math.asinh(1.0)
    assert abs(f(z0)) < 1e-15
    assert abs(f_inv(0.0) - z0) < 1e-15

    print(
        f"[PASS] Exact inverse on {count} targets in D: "
        f"max|f(f_inv(w))-w|={max_roundtrip_w:.2e}, "
        f"max|f_inv(f(z))-z|={max_roundtrip_z:.2e}, f(i*asinh(1))=0"
    )


def test_boundary_and_orientation() -> None:
    # Left ray: x = -pi/2, y from +inf down to 0 -> upper-right quarter-circle 1 -> i
    prev_arg = 0.0
    for y in [10.0, 3.0, 1.0, 0.3, 0.0]:
        w = f(complex(-math.pi / 2, y))
        assert abs(abs(w) - 1.0) < 1e-14
        arg = math.atan2(w.imag, w.real)
        assert arg >= prev_arg - 1e-12
        prev_arg = arg
    assert abs(f(complex(-math.pi / 2, 0.0)) - 1j) < 1e-14

    # Bottom segment: x from -pi/2 to pi/2, y = 0 -> left semicircle i -> -1 -> -i
    prev_arg = math.pi / 2
    for x in [-math.pi / 2, -1.0, -0.3, 0.0, 0.3, 1.0, math.pi / 2]:
        w = f(complex(x, 0.0))
        assert abs(abs(w) - 1.0) < 1e-14
        arg = math.atan2(w.imag, w.real)
        if arg < 0:
            arg += 2 * math.pi
        assert arg >= prev_arg - 1e-12
        prev_arg = arg
    assert abs(f(0.0) - (-1.0)) < 1e-14
    assert abs(f(complex(math.pi / 2, 0.0)) - (-1j)) < 1e-14

    # Right ray: x = pi/2, y from 0 to +inf -> lower-right quarter-circle -i -> 1
    prev_arg = 1.5 * math.pi
    for y in [0.0, 0.3, 1.0, 3.0, 10.0]:
        w = f(complex(math.pi / 2, y))
        assert abs(abs(w) - 1.0) < 1e-14
        arg = math.atan2(w.imag, w.real)
        if arg <= 0:
            arg += 2 * math.pi
        assert arg >= prev_arg - 1e-12
        prev_arg = arg

    print("[PASS] Boundary segments map onto |w|=1 with anticlockwise orientation (1 -> i -> -1 -> -i -> 1)")


def contour_wind_count(w0: complex) -> complex:
    # Integrate (1/(2*pi*i)) * f'(z)/(f(z)-w0) around a positively oriented rectangle inside Omega
    # containing f_inv(w0)
    z0 = f_inv(w0)
    x_min = -math.pi / 2 + 0.02
    x_max = math.pi / 2 - 0.02
    y_min = 0.02
    y_max = max(5.0, z0.imag + 2.0)
    assert x_min < z0.real < x_max and y_min < z0.imag < y_max

    corners = [
        complex(x_min, y_min),
        complex(x_max, y_min),
        complex(x_max, y_max),
        complex(x_min, y_max),
    ]
    total = 0j
    n_seg = 800  # even for Simpson's rule
    for k in range(4):
        a = corners[k]
        b = corners[(k + 1) % 4]
        dz = (b - a) / n_seg
        g = lambda z: f_prime(z) / (f(z) - w0)
        s = g(a) + g(b)
        for j in range(1, n_seg):
            z = a + j * dz
            s += (4 if j % 2 == 1 else 2) * g(z)
        total += s * dz / 3.0
    return total / (2j * math.pi)


def test_argument_principle() -> None:
    targets = [0.0 + 0j, 0.4 + 0.3j, -0.6 + 0.2j, -0.2 - 0.7j, 0.7 - 0.4j]
    max_err = 0.0
    for w0 in targets:
        n = contour_wind_count(w0)
        err = abs(n - 1.0)
        max_err = max(max_err, err)
        assert err < 1e-10, f"Expected winding 1 for w0={w0}, got {n}"
    print(f"[PASS] Argument principle confirms unique preimage in Omega for {len(targets)} interior targets (max_err={max_err:.2e})")


if __name__ == "__main__":
    test_forward_mapping()
    test_bijectivity_and_inverse()
    test_boundary_and_orientation()
    test_argument_principle()
    print("ALL CHECKS PASSED FOR IB/2007/P2/q14F")
