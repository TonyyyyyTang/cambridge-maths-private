#!/usr/bin/env python3
"""Independent verification script for IB/2004/P4/q4E."""

import cmath
import math
from fractions import Fraction


def binom_half(n: int) -> Fraction:
    """Exact rational binomial coefficient C(1/2, n)."""
    num = Fraction(1)
    for k in range(n):
        num *= Fraction(1, 2) - k
    return num / math.factorial(n)


def phi_series(u: complex, coeffs: list[float]) -> complex:
    total = 0j
    p = 1.0 + 0j
    for c in coeffs:
        total += c * p
        p *= u
    return total


def phi_deriv_series(u: complex, coeffs: list[float]) -> complex:
    total = 0j
    p = 1.0 + 0j
    for n in range(1, len(coeffs)):
        total += n * coeffs[n] * p
        p *= u
    return total


def h_principal(z: complex) -> complex:
    """Explicit analytic square root on D' = C \\ (-inf, 0].

    Mathematically h(x+iy) = sqrt((r+x)/2) + i * y / sqrt(2*(r+x)).
    For x < 0, we use the exact algebraic identity r + x = y^2 / (r - x)
    to avoid floating-point cancellation near the negative real axis.
    """
    x, y = z.real, z.imag
    r = math.hypot(x, y)
    r_plus_x = (r + x) if x >= 0.0 else (y * y) / (r - x)
    assert r_plus_x > 0.0, f"Point {z} lies on the branch cut (-inf, 0]"
    return math.sqrt(0.5 * r_plus_x) + 1j * (y / math.sqrt(2.0 * r_plus_x))


def main() -> None:
    print("=== IB/2004/P4/q4E Verification ===")

    z0 = 3.0 + 3.0j
    assert abs(z0) == math.sqrt(18.0) and abs(z0) > 1.0

    # 1. Exact binomial coefficient identity (m+1)*C(1/2, m+1) + m*C(1/2, m) = (1/2)*C(1/2, m)
    max_n = 45
    exact_b = [binom_half(n) for n in range(max_n + 1)]
    for m in range(max_n):
        lhs = (m + 1) * exact_b[m + 1] + m * exact_b[m]
        rhs = Fraction(1, 2) * exact_b[m]
        assert lhs == rhs, f"Identity failed at m={m}: {lhs} != {rhs}"
    print(f"[PASS] Exact differential recurrence (m+1)C(1/2,m+1) + m*C(1/2,m) = (1/2)C(1/2,m) verified for m=0..{max_n-1}")

    float_b = [float(x) for x in exact_b]

    # 2. Check ODE (1+u)*phi'(u) = (1/2)*phi(u) and phi(u)^2 = 1 + u on |u| < 1
    for u in [0.0 + 0j, 0.3 + 0.4j, -0.5 + 0.2j, 0.1 - 0.6j]:
        p = phi_series(u, float_b)
        dp = phi_deriv_series(u, float_b)
        assert abs((1.0 + u) * dp - 0.5 * p) < 1e-11
        assert abs(p * p - (1.0 + u)) < 1e-11
    print("[PASS] Binomial series satisfies (1+u)phi'(u) = (1/2)phi(u) and phi(u)^2 = 1+u on |u| < 1")

    # 3. Construct f(z) = c * phi((z - z0)/z0) on D = {|z - (3+3i)| < 1}
    c = (abs(z0) ** 0.5) * cmath.exp(1j * math.pi / 8.0)
    assert abs(c * c - z0) < 1e-14

    def f_disc(z: complex) -> complex:
        return c * phi_series((z - z0) / z0, float_b)

    for rho in [0.0, 0.3, 0.7, 0.99]:
        for theta in [0.0, 1.1, 2.5, 4.2, 5.8]:
            z = z0 + rho * cmath.exp(1j * theta)
            # Confirm z in D => z in first quadrant => z in D'
            assert z.real > 2.0 and z.imag > 2.0
            fz = f_disc(z)
            assert abs(fz * fz - z) < 1e-14, f"f(z)^2 != z at z={z}"
            # Also confirm agreement with principal root h on D
            assert abs(fz - h_principal(z)) < 1e-14, f"f(z) != h(z) at z={z}"
    print("[PASS] Part (i): f(z)^2 = z on D = {|z-(3+3i)| < 1} and D subset D' verified (< 1e-14)")

    # 4. Verify h(z) on all of D' = C \ (-inf, 0]: h(z)^2 = z, polar match, complex differentiability
    d_prime_pts = [
        1.0 + 0j, 5.0 + 0j, 0.01 + 0j,
        3.0 + 3.0j, -2.0 + 3.0j, -2.0 - 3.0j,
        -1.0 + 1e-5j, -1.0 - 1e-5j, 0.0 + 2.0j, 0.0 - 2.0j,
    ]
    for z in d_prime_pts:
        hz = h_principal(z)
        r, theta = cmath.polar(z)  # theta in (-pi, pi]
        assert -math.pi < theta < math.pi
        polar_root = math.sqrt(r) * cmath.exp(0.5j * theta)
        assert hz.real > 0.0
        assert abs(hz * hz - z) < 1e-13
        assert abs(hz - polar_root) < 1e-13

        # Verify complex derivative h'(z) = 1/(2*h(z)) from real and imaginary directions
        step = 1e-8
        d_real = (h_principal(z + step) - hz) / step
        d_imag = (h_principal(z + 1j * step) - hz) / (1j * step)
        exact_deriv = 1.0 / (2.0 * hz)
        assert abs(d_real - exact_deriv) < 1e-5 * max(1.0, abs(exact_deriv))
        assert abs(d_imag - exact_deriv) < 1e-5 * max(1.0, abs(exact_deriv))
    print("[PASS] Parts (ii)-(iii): h(z) = sqrt((r+x)/2) + i*y/sqrt(2(r+x)) satisfies h^2=z and h'=1/(2h) on D'")

    # 5. Jump discontinuity across negative real axis at z = -1 (both vertical and circular approach)
    for eps in [1e-4, 1e-7, 1e-10]:
        h_above = h_principal(-1.0 + 1j * eps)
        h_below = h_principal(-1.0 - 1j * eps)
        assert abs(h_above - 1j) < 1e-3
        assert abs(h_below - (-1j)) < 1e-3
        c_above = h_principal(cmath.exp(1j * (math.pi - eps)))
        c_below = h_principal(cmath.exp(1j * (-math.pi + eps)))
        assert abs(c_above - 1j) < 1e-3
        assert abs(c_below - (-1j)) < 1e-3
    jump = abs(h_principal(-1.0 + 1e-10j) - h_principal(-1.0 - 1e-10j))
    print(f"[PASS] Part (iii): lim_{{y->0+}} h(-1+iy) = +i, lim_{{y->0-}} h(-1+iy) = -i (jump = {jump:.10f} = 2)")

    # 6. Bonus check: winding number obstruction (1/(2*pi*i)) oint_{|z|=1} (1/(2z)) dz = 1/2 not in Z
    steps = 1024
    wind = 0j
    for k in range(steps):
        theta = 2.0 * math.pi * k / steps
        z = cmath.exp(1j * theta)
        dz_dtheta = 1j * z
        wind += (1.0 / (2.0 * z)) * dz_dtheta
    wind /= (steps * 1j)
    assert abs(wind - 0.5) < 1e-14
    print(f"[PASS] Consistency check: (1/(2*pi*i)) oint_{{|z|=1}} (1/(2z)) dz = {wind.real:.12f} (1/2, not an integer)")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
