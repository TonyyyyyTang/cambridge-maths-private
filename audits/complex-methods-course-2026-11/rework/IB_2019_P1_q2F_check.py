#!/usr/bin/env python3
"""Independent verification script for IB/2019/P1/q2F.

Verifies:
1. Partial fraction identity 10/((z+2)(z^2+1)) = 2/(z+2) + (4-2z)/(z^2+1).
2. Laurent coefficients a_n on A1 = {0 < |z| < 1} via Cauchy's integral formula on |z| = 0.3 and 0.7.
3. Laurent coefficients b_n on A2 = {1 < |z| < 2} via Cauchy's integral formula on |z| = 1.2 and 1.8.
4. Direct partial-sum convergence of both Laurent series to f(z) at multiple complex points in A1 and A2.
"""

import cmath
import math


def f(z):
    return 10.0 / ((z + 2.0) * (z * z + 1.0))


def pf(z):
    return 2.0 / (z + 2.0) + (4.0 - 2.0 * z) / (z * z + 1.0)


def coeff_A1(n):
    if n < 0:
        return 0.0
    if n % 2 == 0:
        k = n // 2
        return (2.0 ** (-n)) + 4.0 * ((-1) ** k)
    else:
        k = (n - 1) // 2
        return -(2.0 ** (-n)) - 2.0 * ((-1) ** k)


def coeff_A2(n):
    if n >= 0:
        return ((-1) ** n) * (2.0 ** (-n))
    m = -n  # m >= 1
    if m % 2 == 1:
        k = (m - 1) // 2
        return -2.0 * ((-1) ** k)
    else:
        k = (m - 2) // 2
        return 4.0 * ((-1) ** k)


def cauchy_coeff(rho, n, N=512):
    """Trapezoidal rule on the circle |z| = rho (exponentially accurate for analytic periodic functions)."""
    total = 0.0j
    for j in range(N):
        theta = 2.0 * math.pi * j / N
        z = rho * cmath.exp(1j * theta)
        # (1 / (2*pi*i)) * int f(z) z^{-n-1} dz = (1 / (2*pi)) * int_0^{2*pi} f(z) z^{-n} dtheta
        total += f(z) * (z ** (-n))
    return total / N


def check_partial_fractions():
    pts = [0.0, 0.3 + 0.4j, -0.5 + 1.2j, 1.5 - 0.7j, 3.0 + 2.0j]
    for z in pts:
        assert abs(f(z) - pf(z)) < 1e-14
    print("[PASS] Partial fraction decomposition matches f(z) across test points")


def check_laurent_coefficients():
    max_err_A1 = 0.0
    for rho, n_range in ((0.3, range(-6, 7)), (0.5, range(-8, 11)), (0.8, range(-8, 11))):
        for n in n_range:
            c_num = cauchy_coeff(rho, n, N=512)
            c_ex = coeff_A1(n)
            err = abs(c_num - c_ex)
            max_err_A1 = max(max_err_A1, err)
            assert err < 1e-10, f"A1 coeff mismatch at rho={rho}, n={n}: num={c_num}, exact={c_ex}"

    max_err_A2 = 0.0
    for rho in (1.2, 1.75):
        for n in range(-10, 11):
            c_num = cauchy_coeff(rho, n, N=512)
            c_ex = coeff_A2(n)
            err = abs(c_num - c_ex)
            max_err_A2 = max(max_err_A2, err)
            assert err < 1e-11, f"A2 coeff mismatch at rho={rho}, n={n}: num={c_num}, exact={c_ex}"

    print(
        f"[PASS] Cauchy integral coefficients verified on A1 (max err = {max_err_A1:.3e}) "
        f"and A2 (max err = {max_err_A2:.3e})"
    )


def check_series_sums():
    # Evaluate truncated Laurent series on A1
    pts_A1 = [0.2 + 0.1j, -0.4 + 0.5j, 0.6j, -0.7]
    max_err_1 = 0.0
    for z in pts_A1:
        s = sum(coeff_A1(n) * (z**n) for n in range(0, 140))
        err = abs(s - f(z))
        max_err_1 = max(max_err_1, err)
        assert err < 1e-12, f"A1 series sum mismatch at z={z}: err={err}"

    # Evaluate truncated Laurent series on A2
    pts_A2 = [1.2 + 0.3j, -1.1 + 0.9j, 1.5j, -1.6 - 0.5j]
    max_err_2 = 0.0
    for z in pts_A2:
        s = sum(coeff_A2(n) * (z**n) for n in range(-180, 180))
        err = abs(s - f(z))
        max_err_2 = max(max_err_2, err)
        assert err < 1e-11, f"A2 series sum mismatch at z={z}: err={err}"

    print(
        f"[PASS] Truncated Laurent series converge to f(z) on A1 (max err = {max_err_1:.3e}) "
        f"and A2 (max err = {max_err_2:.3e})"
    )


if __name__ == "__main__":
    check_partial_fractions()
    check_laurent_coefficients()
    check_series_sums()
    print("ALL CHECKS PASSED for IB/2019/P1/q2F")
