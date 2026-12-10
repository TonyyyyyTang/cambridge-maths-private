#!/usr/bin/env python3
"""Independent verification script for IB/2007/P1/q3F: Taylor series of 2z/(z^2+1) around z0=1."""

import cmath
import math
from fractions import Fraction


def f(z: complex) -> complex:
    return 2.0 * z / (z * z + 1.0)


def a_trig(n: int) -> float:
    return ((-1) ** n) * (2.0 ** ((1 - n) / 2.0)) * math.cos((n + 1) * math.pi / 4.0)


def a_complex(n: int) -> complex:
    return ((-1) ** n) * ((1.0 - 1j) ** (-(n + 1)) + (1.0 + 1j) ** (-(n + 1)))


def a_mod4_exact(n: int) -> Fraction:
    k, r = divmod(n, 4)
    if r == 0:
        return Fraction((-1) ** k, 2 ** (2 * k))
    elif r == 1:
        return Fraction(0)
    elif r == 2:
        return Fraction((-1) ** (k + 1), 2 ** (2 * k + 1))
    else:  # r == 3
        return Fraction((-1) ** k, 2 ** (2 * k + 1))


def exact_coeffs_from_recurrence(max_n: int) -> list[Fraction]:
    """From (1 + w + w^2/2) * sum_{n>=0} a_n w^n = 1 + w."""
    a = [Fraction(0)] * (max_n + 1)
    a[0] = Fraction(1)
    if max_n >= 1:
        a[1] = Fraction(0)
    for n in range(2, max_n + 1):
        a[n] = -a[n - 1] - Fraction(1, 2) * a[n - 2]
    return a


def cauchy_taylor_coeff(func, z0: complex, n: int, rho: float = 1.0, steps: int = 2048) -> complex:
    total = 0j
    for k in range(steps):
        theta = 2.0 * math.pi * k / steps
        w = rho * cmath.exp(1j * theta)
        total += func(z0 + w) * (w ** (-n))
    return total / steps


def cauchy_residue(func, z0: complex, r: float = 1e-3, steps: int = 512) -> complex:
    total = 0j
    for k in range(steps):
        theta = 2.0 * math.pi * k / steps
        z = z0 + r * cmath.exp(1j * theta)
        dz_dtheta = 1j * r * cmath.exp(1j * theta)
        total += func(z) * dz_dtheta
    return total / (steps * 1j)


def main() -> None:
    print("=== IB/2007/P1/q3F Verification ===")

    max_n = 120
    a_rec = exact_coeffs_from_recurrence(max_n)

    # 1. Exact agreement among recurrence, mod-4 exact, trigonometric, and complex formulas
    for n in range(max_n + 1):
        exact = a_mod4_exact(n)
        assert a_rec[n] == exact, f"Recurrence vs mod4 mismatch at n={n}: {a_rec[n]} vs {exact}"
        t_val = a_trig(n)
        c_val = a_complex(n)
        scale = max(1.0, abs(float(exact)))
        assert abs(t_val - float(exact)) < 1e-13 * scale, f"Trig mismatch at n={n}"
        assert abs(c_val.imag) < 1e-13 * scale, f"Non-zero imag at n={n}: {c_val}"
        assert abs(c_val.real - float(exact)) < 1e-13 * scale, f"Complex mismatch at n={n}"
    print(f"[PASS] First 9 coefficients: {[str(a_rec[n]) for n in range(9)]}")
    print(f"[PASS] All 4 coefficient representations agree for n = 0..{max_n}")

    # 2. Cauchy integral check for n = 0..12
    for n in range(13):
        c_num = cauchy_taylor_coeff(f, 1.0, n, rho=1.0)
        assert abs(c_num - float(a_rec[n])) < 1e-12, f"Cauchy coeff mismatch at n={n}: {c_num} vs {a_rec[n]}"
    print("[PASS] Cauchy integral Taylor coefficients a_0..a_12 match exact values (< 1e-12)")

    # 3. Series evaluation inside |z - 1| < sqrt(2)
    r_exact = math.sqrt(2.0)
    test_zs = [
        1.0 + 0.3 + 0.4j,          # |z-1| = 0.5
        1.0 - 0.8 + 0.6j,          # |z-1| = 1.0
        1.0 + 1.15 * cmath.exp(1j * 2.1),  # |z-1| = 1.15 < sqrt(2)
        0.0,                       # |z-1| = 1.0 -> f(0) = 0
        2.0,                       # |z-1| = 1.0 -> f(2) = 4/5
    ]
    for z in test_zs:
        w = z - 1.0
        assert abs(w) < r_exact
        approx = sum(float(a_rec[n]) * (w ** n) for n in range(max_n + 1))
        err = abs(approx - f(z))
        assert err < 1e-9, f"Series error at z={z}: {err}"
    print("[PASS] Taylor series converges to 2z/(z^2+1) inside |z-1| < sqrt(2) (err < 1e-9)")

    # 4. Radius of convergence R = sqrt(2)
    limsup_est = max(abs(float(a_rec[n])) ** (1.0 / n) for n in range(max_n - 3, max_n + 1))
    r_est = 1.0 / limsup_est
    print(f"       Cauchy-Hadamard estimate at n~{max_n}: R = {r_est:.12f} (sqrt(2) = {r_exact:.12f})")
    # Exact max over 4k, 4k+2, 4k+3 is at 4k+3: (2^{1/2} * 2^{-(4k+3)/2})^{1/(4k+3)} -> 1/sqrt(2)
    # Check exact subsequence a_{4k}^{1/(4k)} = 1/sqrt(2)
    for k in [1, 5, 10, 20, 30]:
        n = 4 * k
        assert abs(abs(float(a_rec[n])) ** (1.0 / n) - 1.0 / r_exact) < 1e-14
    print("[PASS] Exact root subsequence |a_{4k}|^{1/(4k)} = 1/sqrt(2), confirming R = sqrt(2)")

    # 5. Poles at z = +/- i at distance sqrt(2) from z0 = 1, and divergence for |z-1| >= sqrt(2)
    for zp in [1j, -1j]:
        assert abs(abs(zp - 1.0) - r_exact) < 1e-15
        res = cauchy_residue(f, zp)
        assert abs(res - 1.0) < 1e-10, f"Res at {zp} = {res}"
    # Divergence at |z-1| = sqrt(2) (terms |a_{4k} w^{4k}| = 1) and |z-1| = 1.5 > sqrt(2)
    w_bdry = r_exact * cmath.exp(1j * 0.7)
    assert abs(abs(float(a_rec[120]) * (w_bdry ** 120)) - 1.0) < 1e-12
    w_out = 1.5
    assert abs(float(a_rec[120]) * (w_out ** 120)) > 1e2
    print("[PASS] Simple poles at z = +/-i (Res = 1, |1 - (+/-i)| = sqrt(2)) and divergence for |z-1| >= sqrt(2)")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
