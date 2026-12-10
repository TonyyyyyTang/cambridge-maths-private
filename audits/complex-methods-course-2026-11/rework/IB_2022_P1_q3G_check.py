#!/usr/bin/env python3
"""Independent verification script for IB/2022/P1/q3G: f(z) = z / sin(z)."""

import cmath
import math
from fractions import Fraction


def f(z: complex) -> complex:
    return z / cmath.sin(z)


def cauchy_laurent_coeff(func, n: int, r: float, steps: int = 2048) -> complex:
    """Compute a_n = (1/(2*pi*i)) * oint_{|z|=r} func(z) / z^{n+1} dz by midpoint rule."""
    # Parameterise z = r * exp(i*theta), dz = i*z dtheta -> (1/(2*pi)) int_0^{2*pi} func(z) z^{-n} dtheta
    total = 0j
    for k in range(steps):
        theta = 2.0 * math.pi * k / steps
        z = r * cmath.exp(1j * theta)
        total += func(z) * (z ** (-n))
    return total / steps


def cauchy_residue(func, z0: complex, r: float = 1e-3, steps: int = 512) -> complex:
    """Compute Res_{z=z0} func(z) via (1/(2*pi*i)) oint_{|z-z0|=r} func(z) dz."""
    total = 0j
    for k in range(steps):
        theta = 2.0 * math.pi * k / steps
        dz_dtheta = 1j * r * cmath.exp(1j * theta)
        z = z0 + r * cmath.exp(1j * theta)
        total += func(z) * dz_dtheta
    return total / (steps * 1j)


def exact_taylor_coeffs(max_k: int) -> list[Fraction]:
    """Compute exact rational coefficients a_{2k} of z/sin(z) = sum_{k>=0} a_{2k} z^{2k}.

    From (sum_{m>=0} (-1)^m z^{2m}/(2m+1)!) * (sum_{k>=0} a_{2k} z^{2k}) = 1.
    """
    g = [Fraction((-1) ** m, math.factorial(2 * m + 1)) for m in range(max_k + 1)]
    a = [Fraction(0)] * (max_k + 1)
    a[0] = Fraction(1)
    for k in range(1, max_k + 1):
        # g[0]*a[k] + sum_{m=1}^k g[m]*a[k-m] = 0
        s = sum(g[m] * a[k - m] for m in range(1, k + 1))
        a[k] = -s / g[0]
    return a


def main() -> None:
    print("=== IB/2022/P1/q3G Verification ===")

    # 1. Limit as z -> 0 along multiple complex directions
    angles = [0.0, math.pi / 4, math.pi / 2, 2.3, -1.7]
    for theta in angles:
        z = 1e-6 * cmath.exp(1j * theta)
        err = abs(f(z) - 1.0)
        assert err < 1e-11, f"Limit check failed at theta={theta}: err={err}"
    print("[PASS] lim_{z->0} z/sin(z) = 1 along 5 complex directions (err < 1e-11)")

    # 2. Negative-index Laurent coefficients on |z| = 1 must vanish (removable singularity)
    for n in [-1, -2, -3, -4]:
        c = cauchy_laurent_coeff(f, n, r=1.0)
        assert abs(c) < 1e-13, f"Non-zero principal part coeff a_{n} = {c}"
    print("[PASS] Principal part Laurent coefficients a_{-1}..a_{-4} vanish (< 1e-13)")

    # 3. Exact Taylor coefficients vs closed values & Cauchy integrals
    max_k = 60
    a_even = exact_taylor_coeffs(max_k)
    expected = {
        0: Fraction(1),
        1: Fraction(1, 6),
        2: Fraction(7, 360),
        3: Fraction(31, 15120),
    }
    for k, val in expected.items():
        assert a_even[k] == val, f"a_{2*k} mismatch: {a_even[k]} vs {val}"
    print(f"[PASS] Exact coefficients: a_0={a_even[0]}, a_2={a_even[1]}, a_4={a_even[2]}, a_6={a_even[3]}")

    for n in range(0, 10):
        c_num = cauchy_laurent_coeff(f, n, r=1.5)
        c_exact = float(a_even[n // 2]) if n % 2 == 0 else 0.0
        assert abs(c_num - c_exact) < 1e-12, f"Cauchy coeff a_{n} mismatch: {c_num} vs {c_exact}"
    print("[PASS] Cauchy integral coefficients a_0..a_9 match exact values (< 1e-12)")

    # 4. Partial sum accuracy inside D(0, pi)
    test_points = [1.0 + 0.5j, -2.0 + 1.5j, 2.5 * cmath.exp(1j * 1.1)]
    for z in test_points:
        assert abs(z) < math.pi
        approx = sum(float(a_even[k]) * (z ** (2 * k)) for k in range(max_k + 1))
        err = abs(approx - f(z))
        assert err < 1e-9, f"Power series error at z={z}: {err}"
    print("[PASS] Power series converges to z/sin(z) inside |z| < pi (err < 1e-9)")

    # 5. Radius of convergence R = pi via Cauchy-Hadamard & ratio test & asymptotics a_{2k} ~ 2/pi^{2k}
    k = max_k
    r_root = float(a_even[k]) ** (-1.0 / (2 * k))
    r_ratio = math.sqrt(float(a_even[k - 1] / a_even[k]))
    asymp_ratio = float(a_even[k]) * (math.pi ** (2 * k)) / 2.0
    print(f"       At k={k}: a_{{2k}}^{{-1/(2k)}} = {r_root:.12f} (pi = {math.pi:.12f})")
    print(f"       At k={k}: sqrt(a_{{2k-2}}/a_{{2k}}) = {r_ratio:.12f}")
    print(f"       At k={k}: a_{{2k}} * pi^{{2k}} / 2 = {asymp_ratio:.15f} (expected -> 1)")
    assert abs(r_ratio - math.pi) < 1e-12
    assert abs(asymp_ratio - 1.0) < 1e-12
    # Root estimate converges O(1/k) because of factor 2^{1/(2k)} -> 1; check exact asymptotic error
    expected_root = math.pi * (2.0 ** (-1.0 / (2 * k)))
    assert abs(r_root - expected_root) < 1e-12
    print("[PASS] Ratio test and asymptotic formula confirm R = pi")

    # 6. Verify simple poles at z = +/- pi via residues, and divergence for |z| > pi
    res_plus_pi = cauchy_residue(f, math.pi)
    res_minus_pi = cauchy_residue(f, -math.pi)
    assert abs(res_plus_pi - (-math.pi)) < 1e-10, f"Res at +pi = {res_plus_pi}"
    assert abs(res_minus_pi - math.pi) < 1e-10, f"Res at -pi = {res_minus_pi}"
    print(f"[PASS] Residues: Res(pi) = {res_plus_pi.real:.10f} (-pi), Res(-pi) = {res_minus_pi.real:.10f} (+pi)")

    # Check terms grow unboundedly for z = 3.2 > pi
    z_out = 3.2
    term_large = float(a_even[max_k]) * (z_out ** (2 * max_k))
    assert term_large > 1.0
    print(f"[PASS] For z={z_out} > pi, |a_{{{2*max_k}}} z^{{{2*max_k}}}| = {term_large:.4f} -> infinity (diverges)")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
