#!/usr/bin/env python3
"""Independent verification script for IB/2007/P1/q13F (Complex Analysis / Complex Methods).

Standard library only (math, cmath).
Verifies:
1. Cauchy's theorem on C_R = Gamma_1 + Gamma_2 + Gamma_3 for f(z) = exp(i z^2)
   across multiple radii R, confirming contour integral = 0 to < 1e-12.
2. Jordan's inequality sin(t) >= (2/pi)*t on [0, pi/2] and the arc estimate
   |int_{Gamma_2} exp(i z^2) dz| <= (pi / (4R)) * (1 - exp(-R^2)).
3. Direct real-variable numerical evaluation of the conditionally convergent improper
   Fresnel integrals int_0^inf sin(x^2) dx and int_0^inf cos(x^2) dx using half-period
   quadrature plus Euler series acceleration, comparing against sqrt(pi / 8) to < 1e-11.
4. Alternative integrand g(z) = exp(-z^2) on the same contour C_R.
"""

import cmath
import math


def simpson(func, a, b, n_intervals=1000):
    assert n_intervals % 2 == 0
    h = (b - a) / n_intervals
    total = func(a) + func(b)
    for k in range(1, n_intervals):
        x = a + k * h
        total += (4 if k % 2 == 1 else 2) * func(x)
    return total * h / 3.0


def euler_transform_alternating(terms):
    """Euler transformation for a strictly alternating series sum_{m=0}^{M-1} terms[m]."""
    # Convert to positive magnitudes a_m = (-1)^m * sign0 * terms[m]
    # Actually Euler's transform works directly with forward differences of signed terms:
    # sum_{m=0}^inf (-1)^m u_m = sum_{k=0}^inf (-1)^k (Delta^k u_0) / 2^{k+1},
    # where u_m = (-1)^m * terms[m] (all same sign).
    u = [((-1) ** m) * terms[m] for m in range(len(terms))]
    # Compute forward differences Delta^k u_0
    diff = list(u)
    result = 0.0
    for k in range(len(terms)):
        result += ((-1) ** k) * diff[0] / (2.0 ** (k + 1))
        diff = [diff[j + 1] - diff[j] for j in range(len(diff) - 1)]
    return result


def test_jordan_and_arc_bound():
    # Check sin(t) >= (2/pi)*t on [0, pi/2]
    for k in range(1001):
        t = (math.pi / 2.0) * k / 1000.0
        assert math.sin(t) >= (2.0 / math.pi) * t - 1e-15

    # Check Cauchy's theorem and arc bound on C_R for f(z) = exp(i z^2)
    for R in [1.0, 2.5, 5.0, 8.0]:
        n_int = int(400 * R * R)
        if n_int % 2 == 1:
            n_int += 1
        n_int = max(n_int, 1000)

        I1 = simpson(lambda x: cmath.exp(1j * x * x), 0.0, R, n_intervals=n_int)
        I2 = simpson(
            lambda th, R=R: cmath.exp(1j * (R * cmath.exp(1j * th)) ** 2) * (1j * R * cmath.exp(1j * th)),
            0.0,
            math.pi / 4.0,
            n_intervals=n_int,
        )
        I3 = -cmath.exp(1j * math.pi / 4.0) * simpson(lambda r: math.exp(-r * r), 0.0, R, n_intervals=2000)

        total = I1 + I2 + I3
        assert abs(total) < 1e-11, f"Cauchy theorem failed at R={R}: |I1+I2+I3|={abs(total)}"

        bound = (math.pi / (4.0 * R)) * (1.0 - math.exp(-R * R))
        assert abs(I2) <= bound + 1e-12, f"Arc bound violated at R={R}: |I2|={abs(I2)} > {bound}"

    print("[PASS] Cauchy's theorem on C_R (|I1+I2+I3| < 1e-11) and arc bound verified for R = 1, 2.5, 5, 8.")


def test_alternative_integrand():
    # Also verify g(z) = exp(-z^2) on C_R
    R = 4.0
    I1 = simpson(lambda x: math.exp(-x * x), 0.0, R, n_intervals=2000)
    I2 = simpson(
        lambda th: cmath.exp(-((R * cmath.exp(1j * th)) ** 2)) * (1j * R * cmath.exp(1j * th)),
        0.0,
        math.pi / 4.0,
        n_intervals=4000,
    )
    I3 = -cmath.exp(1j * math.pi / 4.0) * simpson(lambda r: cmath.exp(-1j * r * r), 0.0, R, n_intervals=4000)
    assert abs(I1 + I2 + I3) < 1e-11
    bound = (math.pi / (4.0 * R)) * (1.0 - math.exp(-R * R))
    assert abs(I2) <= bound + 1e-12
    print("[PASS] Alternative integrand g(z) = exp(-z^2) on C_R also satisfies Cauchy's theorem & arc bound.")


def test_real_fresnel_integrals():
    target = math.sqrt(math.pi / 8.0)

    # Sine Fresnel integral: break into half-periods [sqrt(k*pi), sqrt((k+1)*pi)]
    K = 30
    M = 30
    head_s = sum(
        simpson(lambda x: math.sin(x * x), math.sqrt(k * math.pi), math.sqrt((k + 1) * math.pi), n_intervals=1200)
        for k in range(K)
    )
    tail_terms_s = [
        simpson(lambda x: math.sin(x * x), math.sqrt(k * math.pi), math.sqrt((k + 1) * math.pi), n_intervals=1200)
        for k in range(K, K + M)
    ]
    # Check alternating signs and decreasing magnitudes
    for j in range(len(tail_terms_s) - 1):
        assert tail_terms_s[j] * tail_terms_s[j + 1] < 0
        assert abs(tail_terms_s[j + 1]) < abs(tail_terms_s[j])
    I_sin = head_s + euler_transform_alternating(tail_terms_s)

    # Cosine Fresnel integral: [0, sqrt(pi/2)] + half-periods [sqrt((k+0.5)*pi), sqrt((k+1.5)*pi)]
    head_c = simpson(lambda x: math.cos(x * x), 0.0, math.sqrt(0.5 * math.pi), n_intervals=1200) + sum(
        simpson(
            lambda x: math.cos(x * x),
            math.sqrt((k + 0.5) * math.pi),
            math.sqrt((k + 1.5) * math.pi),
            n_intervals=1200,
        )
        for k in range(K)
    )
    tail_terms_c = [
        simpson(
            lambda x: math.cos(x * x),
            math.sqrt((k + 0.5) * math.pi),
            math.sqrt((k + 1.5) * math.pi),
            n_intervals=1200,
        )
        for k in range(K, K + M)
    ]
    for j in range(len(tail_terms_c) - 1):
        assert tail_terms_c[j] * tail_terms_c[j + 1] < 0
        assert abs(tail_terms_c[j + 1]) < abs(tail_terms_c[j])
    I_cos = head_c + euler_transform_alternating(tail_terms_c)

    err_s = abs(I_sin - target)
    err_c = abs(I_cos - target)
    assert err_s < 1e-11, f"Fresnel sin mismatch: {I_sin} vs {target} (err={err_s})"
    assert err_c < 1e-11, f"Fresnel cos mismatch: {I_cos} vs {target} (err={err_c})"

    print(
        f"[PASS] Direct real Fresnel integrals match sqrt(pi/8) = {target:.15f}: "
        f"I_sin err = {err_s:.2e}, I_cos err = {err_c:.2e}."
    )


if __name__ == "__main__":
    test_jordan_and_arc_bound()
    test_alternative_integrand()
    test_real_fresnel_integrals()
    print("ALL CHECKS PASSED FOR IB/2007/P1/q13F.")
