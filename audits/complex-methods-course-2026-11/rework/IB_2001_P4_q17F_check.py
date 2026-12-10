#!/usr/bin/env python3
"""Independent verification for IB/2001/P4/q17F."""

import cmath
import math


def integrand(z: complex, a: float, x: float) -> complex:
    return (z * cmath.sin(x * z)) / ((a * a + z * z) * cmath.sin(math.pi * z))


def simpson_segment(func, z0: complex, z1: complex, n: int = 400) -> complex:
    assert n % 2 == 0
    dz = (z1 - z0) / n
    total = func(z0) + func(z1)
    for k in range(1, n):
        z = z0 + k * dz
        total += (4.0 if k % 2 == 1 else 2.0) * func(z)
    return (dz / 3.0) * total


def simpson_arc(func, center: complex, radius: float, th0: float, th1: float, n: int = 800) -> complex:
    assert n % 2 == 0
    dt = (th1 - th0) / n

    def g(th: float) -> complex:
        z = center + radius * cmath.exp(1j * th)
        dz_dth = 1j * radius * cmath.exp(1j * th)
        return func(z) * dz_dth

    total = g(th0) + g(th1)
    for k in range(1, n):
        th = th0 + k * dt
        total += (4.0 if k % 2 == 1 else 2.0) * g(th)
    return (dt / 3.0) * total


def exact_rhs(a: float, x: float) -> float:
    return -math.pi * math.sinh(a * x) / math.sinh(a * math.pi)


def main() -> None:
    cases = [
        (1.0, 0.7),
        (1.0, -1.9),
        (-1.3, 2.1),
        (0.4, 1.2),
        (2.2, 0.0),
        (0.8, -2.7),
    ]

    max_rect_err = 0.0
    max_uhp_err = 0.0
    max_lhp_err = 0.0
    max_series_err = 0.0

    for a, x in cases:
        eps = 0.4 * abs(a)
        f = lambda z, a=a, x=x: integrand(z, a, x)

        # 1. Verify Method 1 on finite rectangle C_N (N = 6, R_N = 6.5)
        N = 6
        RN = N + 0.5
        c_top = simpson_segment(f, RN + 1j * eps, -RN + 1j * eps, n=7200)
        c_left = simpson_segment(f, -RN + 1j * eps, -RN - 1j * eps, n=400)
        c_bot = simpson_segment(f, -RN - 1j * eps, RN - 1j * eps, n=7200)
        c_right = simpson_segment(f, RN - 1j * eps, RN + 1j * eps, n=400)
        I_rect = c_top + c_left + c_bot + c_right

        partial_sum = sum(
            ((-1) ** n) * n * math.sin(n * x) / (a * a + n * n) for n in range(-N, N + 1)
        )
        I_res_in = 2j * partial_sum
        rect_err = abs(I_rect - I_res_in)
        max_rect_err = max(max_rect_err, rect_err)
        assert rect_err < 1e-10, f"Rect mismatch for (a={a}, x={x}): {rect_err}"

        # 2. Verify Method 2 exact closed contours in UHP and LHP (clockwise!)
        # UHP clockwise: (+R + i*eps -> -R + i*eps) + arc (-Gamma_R^+: pi -> 0)
        R = 5.5
        uhp_line = simpson_segment(f, R + 1j * eps, -R + 1j * eps, n=7200)
        uhp_arc = simpson_arc(f, 1j * eps, R, math.pi, 0.0, n=3600)
        I_uhp_closed = uhp_line + uhp_arc
        expected_half = -1j * math.pi * math.sinh(a * x) / math.sinh(a * math.pi)
        uhp_err = abs(I_uhp_closed - expected_half)
        max_uhp_err = max(max_uhp_err, uhp_err)
        assert uhp_err < 1e-10, f"UHP mismatch for (a={a}, x={x}): {uhp_err}"

        # LHP clockwise: (-R - i*eps -> +R - i*eps) + arc (0 -> -pi)
        lhp_line = simpson_segment(f, -R - 1j * eps, R - 1j * eps, n=7200)
        lhp_arc = simpson_arc(f, -1j * eps, R, 0.0, -math.pi, n=3600)
        I_lhp_closed = lhp_line + lhp_arc
        lhp_err = abs(I_lhp_closed - expected_half)
        max_lhp_err = max(max_lhp_err, lhp_err)
        assert lhp_err < 1e-10, f"LHP mismatch for (a={a}, x={x}): {lhp_err}"

        # 3. Verify series sum matches RHS = -pi * sinh(a*x) / sinh(a*pi)
        # Split n/(a^2+n^2) = 1/n - a^2/(n*(a^2+n^2)), using 2*sum_{n>=1} (-1)^n sin(n*x)/n = -x
        # Also verify raw partial sum directly approaches RHS
        accel_tail = -2.0 * a * a * sum(
            ((-1) ** n) * math.sin(n * x) / (n * (a * a + n * n)) for n in range(1, 50000)
        )
        s_accel = -x + accel_tail
        rhs = exact_rhs(a, x)
        ser_err = abs(s_accel - rhs)
        max_series_err = max(max_series_err, ser_err)
        assert ser_err < 1e-9, f"Series mismatch for (a={a}, x={x}): {ser_err}"

        # Direct unaccelerated partial sum (alternating-type average of N and N+1 to verify sign/magnitude)
        N_raw = 2000
        s_raw1 = 2.0 * sum(
            ((-1) ** n) * n * math.sin(n * x) / (a * a + n * n) for n in range(1, N_raw + 1)
        )
        s_raw2 = s_raw1 + 2.0 * ((-1) ** (N_raw + 1)) * (N_raw + 1) * math.sin((N_raw + 1) * x) / (
            a * a + (N_raw + 1) ** 2
        )
        assert abs(0.5 * (s_raw1 + s_raw2) - rhs) < 5e-3

    # 4. Verify Jordan's Lemma bound and decay on upper semicircle as R increases
    a0, x0, eps0 = 1.0, 2.0, 0.3
    f0 = lambda z: integrand(z, a0, x0)
    radii = [3.5, 10.5, 25.5, 50.5]
    arc_vals = []
    jordan_bounds = []
    for R in radii:
        val = abs(simpson_arc(f0, 1j * eps0, R, 0.0, math.pi, n=3600))
        M_R = (R + eps0) / (((R - eps0) ** 2 - a0 * a0) * (1.0 - math.exp(-2.0 * math.pi * eps0)))
        j_bound = M_R * (
            math.pi * math.exp(-(math.pi - x0) * eps0) / (math.pi - x0)
            + math.pi * math.exp(-(math.pi + x0) * eps0) / (math.pi + x0)
        )
        assert val <= j_bound, f"Jordan bound violated at R={R}: {val} > {j_bound}"
        arc_vals.append(val)
        jordan_bounds.append(j_bound)
    for i in range(len(jordan_bounds) - 1):
        assert jordan_bounds[i] > jordan_bounds[i + 1]
    assert arc_vals[-1] < 5e-2 and jordan_bounds[-1] < 0.15

    # 5. Verify a = 0 case: closed UHP/LHP contour has no poles => I = 0, Res_{z=0} = x/pi
    x_test = 1.3
    f_zero = lambda z: integrand(z, 0.0, x_test)
    N = 6
    RN = N + 0.5
    eps_z = 0.3
    I_zero_rect = (
        simpson_segment(f_zero, RN + 1j * eps_z, -RN + 1j * eps_z, n=3600)
        + simpson_segment(f_zero, -RN + 1j * eps_z, -RN - 1j * eps_z, n=400)
        + simpson_segment(f_zero, -RN - 1j * eps_z, RN - 1j * eps_z, n=3600)
        + simpson_segment(f_zero, RN - 1j * eps_z, RN + 1j * eps_z, n=400)
    )
    res_zero_sum = 2j * (x_test + sum(((-1) ** n) * math.sin(n * x_test) / n for n in range(-N, N + 1) if n != 0))
    assert abs(I_zero_rect - res_zero_sum) < 1e-10

    print("IB/2001/P4/q17F verification PASSED")
    print(f"  max Method 1 rectangle error   = {max_rect_err:.3e}")
    print(f"  max Method 2 UHP contour error = {max_uhp_err:.3e}")
    print(f"  max Method 2 LHP contour error = {max_lhp_err:.3e}")
    print(f"  max series vs RHS error        = {max_series_err:.3e}")
    print(f"  Jordan arc |int| at R={radii}: {[round(v, 5) for v in arc_vals]}")
    print(f"  Jordan bounds    at R={radii}: {[round(v, 5) for v in jordan_bounds]}")


if __name__ == "__main__":
    main()
