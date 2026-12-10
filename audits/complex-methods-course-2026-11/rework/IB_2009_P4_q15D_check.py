#!/usr/bin/env python3
"""Independent verification script for IB/2009/P4/q15D.

Verifies:
1. Inverse FT of exp(-|k|*y) equals v(x, y) = y / (pi * (x^2 + y^2)) for y > 0.
2. FT of u0(x) = 1/(x^2 + a^2) (a > 0) equals (pi/a)*exp(-a*|k|) via direct quadrature
   and finite semicircular contour integration (both k <= 0 and k > 0).
3. Poisson convolution integral int u0(t) v(x-t, y) dt equals (y+a)/(a*(x^2 + (y+a)^2))
   for a > 0 across multiple (x, y, a), including (x, y) = (0, a).
4. Closed-form u(x, y) satisfies Laplace's equation u_xx + u_yy = 0, u(x, 0) = u0(x),
   and u(x, y) -> 0 as y -> inf.
5. General Poisson integral satisfies Laplace's equation and BCs for u0(x) = exp(-x^2).
6. Sign subtlety: for a < 0, true solution uses |a|, not raw a.
"""

import cmath
import math


def simpson(func, a, b, n):
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    s = func(a) + func(b)
    for j in range(1, n):
        x = a + j * h
        s += (4.0 if j % 2 == 1 else 2.0) * func(x)
    return s * (h / 3.0)


def v_kernel(x, y):
    return y / (math.pi * (x * x + y * y))


def u_closed(x, y, a):
    return (y + a) / (a * (x * x + (y + a) ** 2))


def check_v_inverse_ft():
    max_err = 0.0
    for y in (0.5, 1.3, 2.5):
        K = 40.0 / y
        for x in (-2.0, 0.0, 0.7, 3.1):
            n = max(4000, int(200 * K * (1.0 + abs(x))))
            if n % 2 == 1:
                n += 1
            # Split at k = 0 because |k| has a kink at 0
            val = (
                simpson(lambda k: cmath.exp(k * y + 1j * k * x), -K, 0.0, n)
                + simpson(lambda k: cmath.exp(-k * y + 1j * k * x), 0.0, K, n)
            ) / (2.0 * math.pi)
            exact = v_kernel(x, y)
            err = abs(val - exact)
            max_err = max(max_err, err)
            assert err < 1e-10, f"v FT mismatch at x={x}, y={y}: {val} vs {exact}"
    print(f"[PASS] Inverse FT of exp(-|k|y) matches v(x, y) = y/(pi(x^2+y^2)) (max err = {max_err:.3e})")


def check_u0_ft_and_contour():
    # Verify finite semicircular contour integral for u0_tilde(k) = int e^{-ikx}/(x^2+a^2) dx
    for a in (0.7, 1.5, 2.3):
        R = 6.0
        for k in (-1.5, -0.4, 0.0, 0.4, 1.5):
            integrand = lambda z: cmath.exp(-1j * k * z) / (z * z + a * a)
            line = (
                simpson(integrand, -R, -2.0, 1200)
                + simpson(integrand, -2.0, 2.0, 2000)
                + simpson(integrand, 2.0, R, 1200)
            )
            if k <= 0.0:
                # Upper semicircle anticlockwise: z = R*e^{i*theta}, theta: 0 -> pi
                arc = simpson(
                    lambda th: integrand(R * cmath.exp(1j * th)) * (1j * R * cmath.exp(1j * th)),
                    0.0,
                    math.pi,
                    2400,
                )
                exact = (math.pi / a) * math.exp(-a * abs(k))
                assert abs((line + arc) - exact) < 1e-11, f"k={k}, a={a}: {line + arc} vs {exact}"
                assert abs(arc) <= math.pi * R / (R * R - a * a) + 1e-12
            else:
                # Lower semicircle clockwise: z = R*e^{i*theta}, theta: 0 -> -pi
                # int_{-R}^R + int_{C_R^-} = -2*pi*i * Res(-ia) = (pi/a)*e^{-a*k}
                arc = simpson(
                    lambda th: integrand(R * cmath.exp(1j * th)) * (1j * R * cmath.exp(1j * th)),
                    0.0,
                    -math.pi,
                    2400,
                )
                exact = (math.pi / a) * math.exp(-a * abs(k))
                assert abs((line + arc) - exact) < 1e-11, f"k={k}, a={a}: {line + arc} vs {exact}"
                assert abs(arc) <= math.pi * R / (R * R - a * a) + 1e-12
    print("[PASS] Contour integration for FT of (x^2+a^2)^(-1) matches (pi/a)*exp(-a|k|) for k <= 0 and k > 0")


def poisson_integral(u0_fn, x, y):
    """Evaluate int_{-inf}^{inf} u0(t) v(x-t, y) dt accurately via tangent substitution t = x + y*tan(theta)."""
    # Substitution t = x + y*tan(theta), dt = y*sec^2(theta) dtheta, (x-t)^2+y^2 = y^2*sec^2(theta)
    # => int_{-inf}^{inf} u0(t) * y/(pi*((x-t)^2+y^2)) dt = (1/pi) * int_{-pi/2}^{pi/2} u0(x + y*tan(theta)) dtheta!
    eps = 1e-12
    return simpson(lambda th: u0_fn(x + y * math.tan(th)), -math.pi / 2.0 + eps, math.pi / 2.0 - eps, 4000) / math.pi


def check_lorentzian_solution():
    max_err = 0.0
    cases = [
        (0.0, 1.0, 1.0),    # pole-merging point (x, y) = (0, a)
        (0.0, 0.5, 2.0),
        (1.3, 0.8, 1.2),
        (-2.4, 3.1, 0.6),
        (0.5, 0.05, 1.5),
    ]
    for x, y, a in cases:
        u0 = lambda t, a=a: 1.0 / (t * t + a * a)
        num = poisson_integral(u0, x, y)
        ex = u_closed(x, y, a)
        err = abs(num - ex)
        max_err = max(max_err, err)
        assert err < 1e-10, f"Mismatch at (x={x}, y={y}, a={a}): num={num}, exact={ex}"

        # Check Laplace's equation u_xx + u_yy = 0 via 2nd-order central finite differences
        h = 1e-4
        uxx = (u_closed(x + h, y, a) - 2.0 * u_closed(x, y, a) + u_closed(x - h, y, a)) / (h * h)
        uyy = (u_closed(x, y + h, a) - 2.0 * u_closed(x, y, a) + u_closed(x, y - h, a)) / (h * h)
        assert abs(uxx + uyy) < 1e-6 * max(1.0, abs(uxx)), f"Laplace failed: {uxx + uyy}"

        # Check boundary value at y = 0
        assert abs(u_closed(x, 0.0, a) - u0(x)) < 1e-14

    # Check decay as y -> inf
    assert u_closed(1.3, 1e5, 1.2) < 1e-5
    print(f"[PASS] Poisson convolution matches closed form (y+a)/(a(x^2+(y+a)^2)) (max err = {max_err:.3e}), Laplace & BCs verified")


def check_general_gaussian_u0():
    u0 = lambda t: math.exp(-t * t)
    # Check Laplace's equation at (x, y) = (0.7, 1.1)
    x, y, h = 0.7, 1.1, 1e-3
    u_c = poisson_integral(u0, x, y)
    uxx = (poisson_integral(u0, x + h, y) - 2.0 * u_c + poisson_integral(u0, x - h, y)) / (h * h)
    uyy = (poisson_integral(u0, x, y + h) - 2.0 * u_c + poisson_integral(u0, x, y - h)) / (h * h)
    assert abs(uxx + uyy) < 1e-6, f"Laplace failed for Gaussian u0: {uxx + uyy}"

    # Check boundary limit y -> 0+ (note u(x, y) - u0(x) = O(y) as y -> 0+)
    # Use direct quadrature in t around x for small y to avoid thin boundary layer in tan(theta)
    def direct_poisson(y_small):
        return simpson(lambda t: u0(t) * v_kernel(x - t, y_small), -10.0, 10.0, 20000)

    u_y1 = direct_poisson(1e-2)
    u_y2 = direct_poisson(2e-3)
    assert abs(u_y2 - u0(x)) < abs(u_y1 - u0(x)) and abs(u_y2 - u0(x)) < 3e-3
    # Check decay as y -> inf
    assert poisson_integral(u0, 0.7, 1e3) < 1e-2
    print("[PASS] General Poisson formula satisfies Laplace equation and BCs for non-Lorentzian u0(x) = exp(-x^2)")


def check_negative_a_subtlety():
    a = -1.5
    u0 = lambda t: 1.0 / (t * t + a * a)
    num = poisson_integral(u0, 0.4, 1.0)
    ex_abs = u_closed(0.4, 1.0, abs(a))
    ex_raw = u_closed(0.4, 1.0, a)
    assert abs(num - ex_abs) < 1e-10
    assert abs(num - ex_raw) > 0.1  # raw formula fails for a < 0
    print("[PASS] Verified edge case: for a < 0, true solution requires |a| instead of a")


if __name__ == "__main__":
    check_v_inverse_ft()
    check_u0_ft_and_contour()
    check_lorentzian_solution()
    check_general_gaussian_u0()
    check_negative_a_subtlety()
    print("ALL CHECKS PASSED for IB/2009/P4/q15D")
