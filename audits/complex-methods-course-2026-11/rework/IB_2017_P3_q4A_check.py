#!/usr/bin/env python3
"""Independent verification script for IB/2017/P3/q4A (Complex Methods).

Standard library only (math, cmath, fractions).
Verifies:
1. Exact rational algebra for partial fractions, initial conditions y(0)=0, y'(0)=1,
   and exact ODE substitution y'' - 4y' + 3y = t * exp(-3t).
2. Numerical Cauchy residue integrals around the poles p = 3, 1, -3 of exp(p*t)*Y(p).
3. Direct numerical forward Laplace transform integral_0^inf y(t) exp(-p*t) dt vs Y(p)
   for complex p with Re(p) > 3.
4. Direct numerical Bromwich integral along Re(p) = gamma > 3 vs y(t).
"""

import cmath
from fractions import Fraction
import math


def y_exact(t):
    return (
        (37.0 / 72.0) * math.exp(3.0 * t)
        - (17.0 / 32.0) * math.exp(t)
        + (5.0 / 288.0 + t / 24.0) * math.exp(-3.0 * t)
    )


def Y_laplace(p):
    return ((p + 3.0) ** 2 + 1.0) / ((p - 1.0) * (p - 3.0) * (p + 3.0) ** 2)


def test_exact_rationals():
    A = Fraction(37, 72)
    B = Fraction(-17, 32)
    C = Fraction(5, 288)
    D = Fraction(1, 24)

    # Check partial fraction identity at multiple rational p values
    for p in [Fraction(0), Fraction(2), Fraction(4), Fraction(-1), Fraction(7, 2)]:
        lhs = ((p + 3) ** 2 + 1) / ((p - 1) * (p - 3) * (p + 3) ** 2)
        rhs = A / (p - 3) + B / (p - 1) + C / (p + 3) + D / ((p + 3) ** 2)
        assert lhs == rhs, f"Partial fraction mismatch at p={p}: {lhs} vs {rhs}"

    # Initial conditions: y(0) = A + B + C, y'(0) = 3A + B - 3C + D
    y0 = A + B + C
    yp0 = 3 * A + B - 3 * C + D
    assert y0 == Fraction(0), f"y(0) = {y0} != 0"
    assert yp0 == Fraction(1), f"y'(0) = {yp0} != 1"

    # Particular part (C + D*t)e^{-3t} into L[y] = y'' - 4y' + 3y:
    # Coefficient of e^{-3t} is 24*C - 10*D; coefficient of t*e^{-3t} is 24*D
    assert 24 * C - 10 * D == Fraction(0)
    assert 24 * D == Fraction(1)

    # Homogeneous parts e^{3t}, e^t satisfy r^2 - 4r + 3 = 0
    for r in [3, 1]:
        assert r * r - 4 * r + 3 == 0

    print("[PASS] Exact Fraction checks: partial fractions, y(0)=0, y'(0)=1, and ODE identity exact.")


def cauchy_residue(func, z0, r=0.25, n_pts=256):
    """Numerical residue via trapezoidal rule on circle |z - z0| = r."""
    total = 0.0j
    for k in range(n_pts):
        theta = 2.0 * math.pi * k / n_pts
        z = z0 + r * cmath.exp(1j * theta)
        dz = 1j * r * cmath.exp(1j * theta)
        total += func(z) * dz
    return total / (1j * n_pts)


def test_residues_and_sum():
    for t in [0.0, 0.25, 0.7, 1.5]:
        integrand = lambda p, t=t: cmath.exp(p * t) * Y_laplace(p)
        r3 = cauchy_residue(integrand, 3.0)
        r1 = cauchy_residue(integrand, 1.0)
        rm3 = cauchy_residue(integrand, -3.0)

        exp_r3 = (37.0 / 72.0) * math.exp(3.0 * t)
        exp_r1 = -(17.0 / 32.0) * math.exp(t)
        exp_rm3 = (5.0 / 288.0 + t / 24.0) * math.exp(-3.0 * t)

        assert abs(r3 - exp_r3) < 1e-12, f"Res at 3 mismatch: {r3} vs {exp_r3}"
        assert abs(r1 - exp_r1) < 1e-12, f"Res at 1 mismatch: {r1} vs {exp_r1}"
        assert abs(rm3 - exp_rm3) < 1e-12, f"Res at -3 mismatch: {rm3} vs {exp_rm3}"
        assert abs((r3 + r1 + rm3) - y_exact(t)) < 1e-12
    print("[PASS] Numerical Cauchy residues at p = 3, 1, -3 match all terms of y(t) to < 1e-12.")


def simpson_complex(func, a, b, n_intervals=4000):
    assert n_intervals % 2 == 0
    h = (b - a) / n_intervals
    total = func(a) + func(b)
    for k in range(1, n_intervals):
        x = a + k * h
        total += (4 if k % 2 == 1 else 2) * func(x)
    return total * h / 3.0


def test_forward_laplace_transform():
    # For Re(p) > 3, integral_0^T y(t) e^{-p t} dt converges exponentially fast.
    for p in [4.5 + 0.0j, 5.0 + 2.0j, 6.0 - 3.5j]:
        T = 25.0  # exp(-(Re(p)-3)*25) <= exp(-37.5) ~ 5e-17
        val = simpson_complex(lambda t, p=p: y_exact(t) * cmath.exp(-p * t), 0.0, T, n_intervals=20000)
        expected = Y_laplace(p)
        err = abs(val - expected)
        assert err < 1e-11, f"Forward Laplace mismatch at p={p}: {val} vs {expected} (err={err})"
    print("[PASS] Forward Laplace transform integral matches Y(p) to < 1e-11 for Re(p) > 3.")


def test_bromwich_integral():
    # Direct integration along Re(p) = gamma = 4.0.
    # Because Y(p) = 1/p^2 + 4/p^3 + O(p^{-4}), subtracting 1/(p-3)^2? Even simpler:
    # integrate directly on [-L, L] with large L, or use the exact tail:
    # For large |s|, e^{(gamma+is)t} Y(gamma+is) ~ -e^{gamma t} e^{i s t} / s^2,
    # whose tail integral for |s| > L is O(1/L). With L = 4000 and midpoint/Simpson we get < 1e-4;
    # subtracting (1/(p-2)^2) whose inverse transform is t e^{2t} makes the integrand O(p^{-3}),
    # giving O(1/L^2) tail accuracy!
    gamma = 4.0
    L = 1000.0
    for t in [0.0, 0.3, 1.0]:
        # Subtract 1/(p - 2)^2 -> inverse Laplace transform is t * exp(2t)
        def g(s, t=t):
            p = gamma + 1j * s
            return cmath.exp(p * t) * (Y_laplace(p) - 1.0 / ((p - 2.0) ** 2))

        integral = simpson_complex(g, -L, L, n_intervals=20000) / (2.0 * math.pi)
        val = integral + t * math.exp(2.0 * t)
        err = abs(val - y_exact(t))
        assert err < 1e-7, f"Bromwich integral mismatch at t={t}: {val} vs {y_exact(t)} (err={err})"
    print("[PASS] Direct numerical Bromwich inversion along Re(p)=4 matches y(t) to < 1e-7 (including t=0).")


def test_ode_numerically():
    # Check finite-difference / analytic derivatives on several t >= 0
    for t in [0.0, 0.1, 0.5, 1.2, 2.0]:
        y = y_exact(t)
        yp = (
            (37.0 / 24.0) * math.exp(3.0 * t)
            - (17.0 / 32.0) * math.exp(t)
            + (1.0 / 24.0 - 3.0 * (5.0 / 288.0 + t / 24.0)) * math.exp(-3.0 * t)
        )
        ypp = (
            (37.0 / 8.0) * math.exp(3.0 * t)
            - (17.0 / 32.0) * math.exp(t)
            + (-6.0 / 24.0 + 9.0 * (5.0 / 288.0 + t / 24.0)) * math.exp(-3.0 * t)
        )
        residual = abs((ypp - 4.0 * yp + 3.0 * y) - t * math.exp(-3.0 * t))
        assert residual < 1e-12, f"ODE residual at t={t}: {residual}"
    print("[PASS] Direct ODE evaluation y'' - 4y' + 3y = t e^{-3t} verified to < 1e-12.")


if __name__ == "__main__":
    test_exact_rationals()
    test_residues_and_sum()
    test_forward_laplace_transform()
    test_bromwich_integral()
    test_ode_numerically()
    print("ALL CHECKS PASSED FOR IB/2017/P3/q4A.")
