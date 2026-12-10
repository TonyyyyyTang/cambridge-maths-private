#!/usr/bin/env python3
"""Independent verification for IB/2026/P3/q3C.

Verifies for real p > 1 (including 1 < p < 2, integer p, and irrational p):
1. Direct numerical quadrature of I = int_0^infinity dx / (1 + x^p) matches (pi/p)*cosec(pi/p).
2. Branch choice arg(z) in (theta_0 - 2*pi, theta_0) with theta_0 = pi*(1 + 1/p) keeps
   z^p = exp(p * log z) holomorphic on an open neighbourhood of the closed indented wedge C_{eps,R}.
3. Residue at z_0 = e^{i*pi/p} equals -(1/p)*e^{i*pi/p} (verified via small-circle Cauchy integral).
4. Exact indented wedge contour integral equals 2*pi*i * Res_{z_0} for finite (eps, R).
5. Arc bounds on Gamma_R and gamma_eps hold and vanish as R -> infinity, eps -> 0+.
"""

import cmath
import math


def simpson(func, a: float, b: float, n: int) -> complex:
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    total = func(a) + func(b)
    for k in range(1, n):
        total += (4 if k % 2 == 1 else 2) * func(a + k * h)
    return total * h / 3.0


def z_pow_branch(r: float, theta: float, p: float) -> complex:
    """Single-valued branch of z^p = exp(p*(ln r + i*theta)) for theta in (theta_0 - 2*pi, theta_0)."""
    theta0 = math.pi * (1.0 + 1.0 / p)
    assert theta0 - 2.0 * math.pi < theta < theta0, (
        f"theta={theta} hits or crosses branch cut theta0={theta0}"
    )
    return (r ** p) * cmath.exp(1j * p * theta)


def z_pow_from_complex(z: complex, p: float) -> complex:
    """Evaluate the chosen branch of z^p from complex z away from the cut ray arg(z) = pi*(1 + 1/p)."""
    theta0 = math.pi * (1.0 + 1.0 / p)
    r = abs(z)
    assert r > 0.0
    theta = math.atan2(z.imag, z.real)  # in (-pi, pi]
    # Shift into (theta0 - 2*pi, theta0)
    while theta <= theta0 - 2.0 * math.pi:
        theta += 2.0 * math.pi
    while theta > theta0:
        theta -= 2.0 * math.pi
    return z_pow_branch(r, theta, p)


def direct_integral(p: float, n: int = 2000) -> float:
    """Split [0, infinity) = [0, 1] U [1, infinity).
    On [0, 1]: substitute x = t^2 so integrand 2*t/(1 + t^{2p}) is C^2 even for p close to 1.
    On [1, infinity): substitute x = s^{-1/(p-1)}, s in (0, 1], giving
      int_1^inf dx/(1+x^p) = (1/(p-1)) * int_0^1 ds / (1 + s^{p/(p-1)}).
    Substitute s = u^2 for extra smoothness at 0.
    """
    q = p / (p - 1.0)
    i1 = simpson(lambda t: 2.0 * t / (1.0 + (t ** (2.0 * p))), 0.0, 1.0, n).real
    i2 = (1.0 / (p - 1.0)) * simpson(
        lambda u: 2.0 * u / (1.0 + (u ** (2.0 * q))), 0.0, 1.0, n
    ).real
    return i1 + i2


def closed_form(p: float) -> float:
    return math.pi / (p * math.sin(math.pi / p))


def test_real_integral() -> None:
    p_values = [1.15, 1.25, math.sqrt(2.0), 1.5, 2.0, 2.5, 3.0, math.pi, 4.0, 7.3]
    max_err = 0.0
    for p in p_values:
        num = direct_integral(p, n=4000)
        exact = closed_form(p)
        err = abs(num - exact)
        max_err = max(max_err, err)
        assert err < 1e-10, f"Mismatch at p={p}: num={num}, exact={exact}, err={err}"
    print(f"[PASS] Direct quadrature matches (pi/p)*cosec(pi/p) for {len(p_values)} values of p>1 (max_err={max_err:.2e})")


def test_residue_and_wedge_contour() -> None:
    p_values = [1.25, 1.5, 2.0, 2.7, 4.0]
    max_res_err = 0.0
    max_wedge_err = 0.0

    for p in p_values:
        # 1. Verify residue at z_0 = e^{i*pi/p} via small circle of radius rho
        z0 = cmath.exp(1j * math.pi / p)
        rho = 0.1 * min(1.0, math.sin(math.pi / p) if p > 2 else 1.0)
        rho = max(rho, 0.05)

        def circle_integrand(phi: float) -> complex:
            z = z0 + rho * cmath.exp(1j * phi)
            dz = 1j * rho * cmath.exp(1j * phi)
            return dz / (1.0 + z_pow_from_complex(z, p))

        res_num = simpson(circle_integrand, 0.0, 2.0 * math.pi, 1000) / (2j * math.pi)
        res_exact = -(1.0 / p) * cmath.exp(1j * math.pi / p)
        res_err = abs(res_num - res_exact)
        max_res_err = max(max_res_err, res_err)
        assert res_err < 1e-12, f"Residue mismatch at p={p}: num={res_num}, exact={res_exact}"

        # 2. Verify full indented wedge contour C_{eps, R} equals 2*pi*i * res_exact
        eps = 0.15
        R = 6.0
        alpha = 2.0 * math.pi / p

        # L1: theta = 0, r from eps to R
        i_L1 = simpson(lambda r: 1.0 / (1.0 + z_pow_branch(r, 0.0, p)), eps, R, 2000)
        # Gamma_R: r = R, theta from 0 to alpha
        i_R = simpson(
            lambda th: (1j * R * cmath.exp(1j * th)) / (1.0 + z_pow_branch(R, th, p)),
            0.0,
            alpha,
            2000,
        )
        # L2: theta = alpha, r from R down to eps
        i_L2 = -cmath.exp(1j * alpha) * simpson(
            lambda r: 1.0 / (1.0 + z_pow_branch(r, alpha, p)), eps, R, 2000
        )
        # gamma_eps: r = eps, theta from alpha down to 0
        i_eps = -simpson(
            lambda th: (1j * eps * cmath.exp(1j * th)) / (1.0 + z_pow_branch(eps, th, p)),
            0.0,
            alpha,
            1000,
        )

        # Check L2 = -e^{2*pi*i/p} * L1
        assert abs(i_L2 + cmath.exp(1j * alpha) * i_L1) < 1e-13

        # Check ML bounds on Gamma_R and gamma_eps
        assert abs(i_R) <= (alpha * R) / (R ** p - 1.0) + 1e-12
        assert abs(i_eps) <= (alpha * eps) / (1.0 - eps ** p) + 1e-12

        total = i_L1 + i_R + i_L2 + i_eps
        expected = 2j * math.pi * res_exact
        wedge_err = abs(total - expected)
        max_wedge_err = max(max_wedge_err, wedge_err)
        assert wedge_err < 1e-11, f"Wedge contour mismatch at p={p}: total={total}, expected={expected}"

    print(
        f"[PASS] Residue and wedge contour theorem verified for p in {p_values}: "
        f"max_res_err={max_res_err:.2e}, max_wedge_err={max_wedge_err:.2e}"
    )


if __name__ == "__main__":
    test_real_integral()
    test_residue_and_wedge_contour()
    print("ALL CHECKS PASSED FOR IB/2026/P3/q3C")
