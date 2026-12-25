#!/usr/bin/env python3
"""
Independent pure-Python verification for IB/2010/P4/q15F.
Metric on open unit disc D = {(x, y) : x^2 + y^2 < 1}:
    ds^2 = (dx^2 + dy^2) / (1 - (x^2 + y^2)).
Verifies:
1. Unit-speed & general constant-speed geodesic parametrizations of diameters
   satisfy the Euler-Lagrange equations of the energy functional (50-digit Decimal).
2. Linear parametrization of a diameter fails the energy Euler-Lagrange equations.
3. Radial distance integral equals arcsin(r) < pi/2; perturbed curves between
   (-r, 0) and (r, 0) are strictly longer than 2*arcsin(r), confirming diam(D) = pi.
4. Area of D_R = {x^2 + y^2 <= R^2} equals -pi * ln(1 - R^2) via both 1D polar
   quadrature and 2D Cartesian quadrature, and diverges to +infinity as R -> 1-.
5. Gaussian curvature K = -2 / (1 - r^2) < 0 (independent finite-difference check).
"""

from decimal import Decimal, getcontext
import math

getcontext().prec = 55


def dec_sin(x: Decimal) -> Decimal:
    """High-precision sine via Taylor series after range reduction."""
    pi = dec_pi()
    two_pi = Decimal(2) * pi
    x = x % two_pi
    if x > pi:
        x -= two_pi
    term = x
    total = x
    x2 = x * x
    n = 1
    while abs(term) > Decimal("1e-52"):
        term = -term * x2 / Decimal((2 * n) * (2 * n + 1))
        total += term
        n += 1
    return total


def dec_cos(x: Decimal) -> Decimal:
    """High-precision cosine via Taylor series after range reduction."""
    pi = dec_pi()
    two_pi = Decimal(2) * pi
    x = x % two_pi
    if x > pi:
        x -= two_pi
    term = Decimal(1)
    total = Decimal(1)
    x2 = x * x
    n = 1
    while abs(term) > Decimal("1e-52"):
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        total += term
        n += 1
    return total


_PI_CACHE = None


def dec_pi() -> Decimal:
    """Compute pi to ~55 digits using Machin's formula."""
    global _PI_CACHE
    if _PI_CACHE is not None:
        return _PI_CACHE

    def arctan_inv(k: int) -> Decimal:
        inv_k = Decimal(1) / Decimal(k)
        inv_k2 = inv_k * inv_k
        term = inv_k
        total = term
        n = 1
        while abs(term) > Decimal("1e-53"):
            term = -term * inv_k2
            total += term / Decimal(2 * n + 1)
            n += 1
        return total

    _PI_CACHE = Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))
    return _PI_CACHE


def energy_L(x: Decimal, y: Decimal, vx: Decimal, vy: Decimal) -> Decimal:
    return (vx * vx + vy * vy) / (Decimal(1) - x * x - y * y)


def num_deriv_4pt(f, t: Decimal, h: Decimal) -> Decimal:
    """4th-order central finite difference: (-f(t+2h)+8f(t+h)-8f(t-h)+f(t-2h))/(12h)."""
    return (
        -f(t + Decimal(2) * h)
        + Decimal(8) * f(t + h)
        - Decimal(8) * f(t - h)
        + f(t - Decimal(2) * h)
    ) / (Decimal(12) * h)


def check_euler_lagrange_for_curve(curve_fn, t_vals, label: str, expect_zero: bool):
    """
    Directly test Euler-Lagrange equations d/dt (dL/dv_i) - dL/dq_i = 0
    using purely numerical derivatives of the raw energy integrand L(x,y,vx,vy).
    """
    h_t = Decimal("1e-9")
    h_q = Decimal("1e-11")
    max_res = Decimal(0)
    max_speed_err = Decimal(0)
    speed0 = None

    for t in t_vals:
        def pos(tau):
            return curve_fn(tau)

        def vel(tau):
            x_p, y_p = pos(tau + h_t), None
            # 4th-order derivative of x(tau), y(tau)
            vx = num_deriv_4pt(lambda u: pos(u)[0], tau, h_t)
            vy = num_deriv_4pt(lambda u: pos(u)[1], tau, h_t)
            return vx, vy

        def dL_dvx(tau):
            x, y = pos(tau)
            vx, vy = vel(tau)
            return num_deriv_4pt(lambda u: energy_L(x, y, u, vy), vx, h_q)

        def dL_dvy(tau):
            x, y = pos(tau)
            vx, vy = vel(tau)
            return num_deriv_4pt(lambda u: energy_L(x, y, vx, u), vy, h_q)

        x, y = pos(t)
        vx, vy = vel(t)
        speed_sq = energy_L(x, y, vx, vy)
        if speed0 is None:
            speed0 = speed_sq
        max_speed_err = max(max_speed_err, abs(speed_sq - speed0))

        dL_dx = num_deriv_4pt(lambda u: energy_L(u, y, vx, vy), x, h_q)
        dL_dy = num_deriv_4pt(lambda u: energy_L(x, u, vx, vy), y, h_q)
        ddt_px = num_deriv_4pt(dL_dvx, t, h_t)
        ddt_py = num_deriv_4pt(dL_dvy, t, h_t)

        res_x = abs(ddt_px - dL_dx)
        res_y = abs(ddt_py - dL_dy)
        max_res = max(max_res, res_x, res_y)

    if expect_zero:
        assert max_res < Decimal("1e-25"), f"{label}: EL residual too large: {max_res}"
        assert max_speed_err < Decimal("1e-30"), f"{label}: speed not constant: {max_speed_err}"
    else:
        assert max_res > Decimal("1e-3"), f"{label}: expected non-zero EL residual, got {max_res}"
    return max_res, speed0, max_speed_err


def simpson(f, a: float, b: float, n: int) -> float:
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        coeff = 4.0 if i % 2 == 1 else 2.0
        s += coeff * f(a + i * h)
    return s * h / 3.0


def adaptive_simpson(f, a: float, b: float, tol: float = 1e-13, max_depth: int = 24) -> float:
    """Adaptive Simpson quadrature for smooth functions with near-endpoint steep gradients."""
    fa, fb = f(a), f(b)
    m = 0.5 * (a + b)
    fm = f(m)
    whole = (b - a) * (fa + 4.0 * fm + fb) / 6.0

    def rec(x0, x1, f0, f1, xm, fxm, s_whole, eps, depth):
        xl = 0.5 * (x0 + xm)
        xr = 0.5 * (xm + x1)
        fxl, fxr = f(xl), f(xr)
        s_left = (xm - x0) * (f0 + 4.0 * fxl + fxm) / 6.0
        s_right = (x1 - xm) * (fxm + 4.0 * fxr + f1) / 6.0
        delta = s_left + s_right - s_whole
        if depth <= 0 or abs(delta) <= 15.0 * eps:
            return s_left + s_right + delta / 15.0
        return (
            rec(x0, xm, f0, fxm, xl, fxl, s_left, 0.5 * eps, depth - 1)
            + rec(xm, x1, fxm, f1, xr, fxr, s_right, 0.5 * eps, depth - 1)
        )

    return rec(a, b, fa, fb, m, fm, whole, tol, max_depth)


def main():
    pi = dec_pi()
    print("=== 1. Geodesic Euler-Lagrange Verification (55-digit Decimal) ===")
    thetas = [Decimal(0), pi / Decimal(6), pi / Decimal(4), Decimal("1.23456"), Decimal("2.71828")]
    s_vals = [Decimal("-1.4"), Decimal("-0.7"), Decimal(0), Decimal("0.55"), Decimal("1.35")]

    for theta in thetas:
        ct, st = dec_cos(theta), dec_sin(theta)
        curve = lambda s, ct=ct, st=st: (dec_sin(s) * ct, dec_sin(s) * st)
        max_res, speed_sq, speed_err = check_euler_lagrange_for_curve(
            curve, s_vals, f"unit-speed theta={theta:.4f}", expect_zero=True
        )
        assert abs(speed_sq - Decimal(1)) < Decimal("1e-30")
        print(f"  theta={float(theta):.5f}: max EL residual = {max_res:.3e}, speed^2 = {float(speed_sq):.15f}")

    # General constant-speed parametrization gamma(t) = (sin(c*t + t0)*cos(th), sin(c*t + t0)*sin(th))
    c = Decimal("2.5")
    t0 = Decimal("0.3")
    th = Decimal("0.9")
    ct, st = dec_cos(th), dec_sin(th)
    curve_gen = lambda t: (dec_sin(c * t + t0) * ct, dec_sin(c * t + t0) * st)
    t_vals = [Decimal("-0.5"), Decimal("-0.1"), Decimal("0.2"), Decimal("0.4")]
    max_res, speed_sq, _ = check_euler_lagrange_for_curve(
        curve_gen, t_vals, "general constant-speed", expect_zero=True
    )
    assert abs(speed_sq - c * c) < Decimal("1e-28")
    print(f"  general c=2.5: max EL residual = {max_res:.3e}, speed^2 = {float(speed_sq):.15f} (expected {float(c*c)})")

    # Naive linear parametrization (t, 0) fails EL for t != 0
    lin_res, _, _ = check_euler_lagrange_for_curve(
        lambda t: (t, Decimal(0)), [Decimal("0.3"), Decimal("0.6")], "linear (t,0)", expect_zero=False
    )
    print(f"  naive linear (t,0) max EL residual = {lin_res:.6f} (non-zero, confirms parametrization matters!)")

    print("\n=== 2. Distance Bound & Global Minimization Verification ===")
    for r in [0.2, 0.5, 0.8, 0.95, 0.99]:
        L_num = adaptive_simpson(lambda t: 1.0 / math.sqrt(1.0 - t * t), 0.0, r, tol=1e-13)
        L_exact = math.asin(r)
        err = abs(L_num - L_exact)
        assert err < 1e-12, f"Radial length mismatch at r={r}: {err}"
        assert L_exact < math.pi / 2.0
        print(f"  r={r:4.2f}: L_num={L_num:.12f}, arcsin(r)={L_exact:.12f}, err={err:.2e} (< pi/2 = {math.pi/2:.6f})")

    # Perturbed curves connecting (-r, 0) to (r, 0): verify strictly longer than 2*arcsin(r)
    for r in [0.5, 0.8, 0.9]:
        base_len = 2.0 * math.asin(r)
        for eps in [0.05, 0.15, -0.2]:
            # y(x) = eps * cos(pi*x / (2r)), stays inside D if r^2 + eps^2 < 1
            if r * r + eps * eps >= 0.99:
                continue
            def integrand(x, r=r, eps=eps):
                y = eps * math.cos(math.pi * x / (2.0 * r))
                dy = -eps * (math.pi / (2.0 * r)) * math.sin(math.pi * x / (2.0 * r))
                return math.sqrt((1.0 + dy * dy) / (1.0 - x * x - y * y))
            pert_len = simpson(integrand, -r, r, 4000)
            assert pert_len > base_len + 1e-6, f"Perturbed curve not longer! {pert_len} vs {base_len}"
        print(f"  r={r:4.2f}: diameter length 2*arcsin(r)={base_len:.10f} < all tested perturbations")

    # Compare arbitrary pairs p, q: d(p,q) <= arcsin(|p|) + arcsin(|q|) < pi
    test_pairs = [
        ((0.99, 0.0), (-0.99, 0.0)),
        ((0.7, 0.7), (-0.7, 0.7)),
        ((0.95, 0.2), (-0.3, -0.9)),
    ]
    for p, q in test_pairs:
        rp = math.hypot(*p)
        rq = math.hypot(*q)
        upper = math.asin(rp) + math.asin(rq)
        assert upper < math.pi
        # Also compute straight Euclidean chord length between p and q
        dx, dy = q[0] - p[0], q[1] - p[1]
        chord_len = simpson(
            lambda t: math.hypot(dx, dy) / math.sqrt(1.0 - (p[0] + t * dx) ** 2 - (p[1] + t * dy) ** 2),
            0.0,
            1.0,
            2000,
        )
        print(f"  p={p}, q={q}: radial-via-0 bound = {upper:.6f} < pi, chord len = {chord_len:.6f}")

    print("\n=== 3. Area Calculation & Unboundedness Verification ===")
    for R in [0.3, 0.5, 0.7, 0.9, 0.99, 0.9999]:
        area_polar = 2.0 * math.pi * adaptive_simpson(lambda r: r / (1.0 - r * r), 0.0, R, tol=1e-12)
        area_exact = -math.pi * math.log(1.0 - R * R)
        rel_err = abs(area_polar - area_exact) / area_exact
        assert rel_err < 1e-11, f"Area mismatch at R={R}: {rel_err}"
        print(f"  R={R:6.4f}: polar_quad={area_polar:10.6f}, -pi*ln(1-R^2)={area_exact:10.6f}, rel_err={rel_err:.2e}")

    # Independent 2D Cartesian integration check on D_R for R = 0.6 (iterated Simpson)
    R_2d = 0.6
    def inner_y_integral(x):
        ymax = math.sqrt(max(0.0, R_2d * R_2d - x * x))
        if ymax < 1e-14:
            return 0.0
        return simpson(lambda y: 1.0 / (1.0 - x * x - y * y), -ymax, ymax, 200)
    # Use substitution x = R_2d * sin(u) to avoid vertical tangent singularity of sqrt(R^2-x^2) at +-R
    area_2d = simpson(
        lambda u: inner_y_integral(R_2d * math.sin(u)) * R_2d * math.cos(u),
        -math.pi / 2.0,
        math.pi / 2.0,
        200,
    )
    area_2d_exact = -math.pi * math.log(1.0 - R_2d * R_2d)
    assert abs(area_2d - area_2d_exact) < 1e-9
    print(f"  2D Cartesian check (R={R_2d}): area_2d={area_2d:.12f}, exact={area_2d_exact:.12f}, err={abs(area_2d-area_2d_exact):.2e}")

    # Divergence as R -> 1-
    prev_area = 0.0
    for k in [1, 2, 4, 8, 12]:
        eps = 10.0 ** (-k)
        # 1 - (1 - eps)^2 = 2*eps - eps^2
        one_minus_R2 = 2.0 * eps - eps * eps
        area_k = -math.pi * math.log(one_minus_R2)
        diam_k = 2.0 * math.asin(1.0 - eps)
        assert area_k > prev_area and diam_k < math.pi
        prev_area = area_k
        print(f"  R = 1 - 1e-{k:2d}: Area(D_R) = {area_k:8.4f} (diverges), diam(D_R) = {diam_k:.8f} (< pi)")

    print("\n=== 4. Gaussian Curvature Sanity Check ===")
    # K = -(1/lambda^2) * Delta(ln lambda), lambda = (1 - x^2 - y^2)^(-1/2)
    h = 1e-5
    def ln_lam(x, y):
        return -0.5 * math.log(1.0 - x * x - y * y)
    for x, y in [(0.0, 0.0), (0.3, -0.4), (-0.6, 0.5), (0.8, 0.1)]:
        lap = (
            ln_lam(x + h, y) + ln_lam(x - h, y) + ln_lam(x, y + h) + ln_lam(x, y - h) - 4.0 * ln_lam(x, y)
        ) / (h * h)
        K_num = -(1.0 - x * x - y * y) * lap
        K_exact = -2.0 / (1.0 - x * x - y * y)
        assert abs(K_num - K_exact) < 1e-4
        print(f"  ({x:4.1f},{y:4.1f}): K_num={K_num:9.6f}, K_exact={K_exact:9.6f}")

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
