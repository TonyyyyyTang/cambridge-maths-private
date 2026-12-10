#!/usr/bin/env python3
"""Independent verification for IB/2018/P4/q14A."""

import cmath
import math


def simpson(func, a: float, b: float, n: int = 2000) -> complex:
    assert n % 2 == 0
    h = (b - a) / n
    total = func(a) + func(b)
    for k in range(1, n):
        x = a + k * h
        total += (4.0 if k % 2 == 1 else 2.0) * func(x)
    return (h / 3.0) * total


def laplace_y_quad(a: float, s: complex) -> complex:
    """Evaluate int_0^infty e^{-s t} e^{-a^2/(4t)} / sqrt(pi t) dt via t = t0 * exp(v)."""
    # At t = t0 * e^v, dt / sqrt(t) = sqrt(t0) * e^{v/2} dv, double-exponential decay as |v| -> infty
    t0 = abs(a) / (2.0 * math.sqrt(s.real))
    V = 8.0

    def integrand(v: float) -> complex:
        t = t0 * math.exp(v)
        return cmath.exp(-s * t - (a * a) / (4.0 * t)) * math.sqrt(t0 / math.pi) * math.exp(0.5 * v)

    return simpson(integrand, -V, V, n=3000)


def laplace_y_closed(a: float, s: complex) -> complex:
    sqrt_s = cmath.sqrt(s)  # principal branch, Re(sqrt_s) > 0 for Re(s) > 0
    return cmath.exp(-abs(a) * sqrt_s) / sqrt_s


def K_heat(r: float, t: float) -> float:
    return math.exp(-(r * r) / (4.0 * t)) / (2.0 * math.sqrt(math.pi * t))


def u_from_kernel(f, x: float, t: float, L_sigma: float = 12.0, n: int = 2000) -> float:
    """Compute int_{-infty}^{infty} K(|x - xi|, t) f(xi) dxi via xi = x + 2*sqrt(t)*v."""
    # With xi = x + 2*sqrt(t)*v, K(|x-xi|, t) dxi = e^{-v^2}/sqrt(pi) dv
    def integrand(v: float) -> float:
        xi = x + 2.0 * math.sqrt(t) * v
        return math.exp(-v * v) * f(xi) / math.sqrt(math.pi)

    return simpson(integrand, -L_sigma, L_sigma, n=n).real


def u_bar_from_kernel(f, x: float, s: float, L: float = 45.0, n: int = 6000) -> float:
    """Compute int_{-infty}^{infty} e^{-|x-xi|*sqrt(s)}/(2*sqrt(s)) f(xi) dxi, split at xi = x."""
    sq = math.sqrt(s)
    left = simpson(lambda xi: math.exp(-sq * (x - xi)) * f(xi) / (2.0 * sq), x - L, x, n=n).real
    right = simpson(lambda xi: math.exp(-sq * (xi - x)) * f(xi) / (2.0 * sq), x, x + L, n=n).real
    return left + right


def main() -> None:
    # 1. Verify Part (a): Laplace transform for positive & negative a, real & complex s (Re s > 0)
    max_laplace_err = 0.0
    a_vals = [-2.5, -0.7, 0.3, 1.4, 3.0]
    s_vals = [0.5 + 0.0j, 2.3 + 0.0j, 1.5 + 2.0j, 0.8 - 1.7j]
    for a in a_vals:
        for s in s_vals:
            val_q = laplace_y_quad(a, s)
            val_c = laplace_y_closed(a, s)
            err = abs(val_q - val_c)
            max_laplace_err = max(max_laplace_err, err)
            assert err < 1e-11, f"Part (a) mismatch for a={a}, s={s}: {err}"

    # Verify the hint integral identity for positive and negative c
    for c in [-1.7, -0.6, 0.8, 2.1]:
        # Substitute x = e^v => dx = e^v dv
        hint_q = simpson(
            lambda v: math.exp(-c * c * math.exp(2 * v) - c * c * math.exp(-2 * v) + v),
            -6.0,
            6.0,
            n=2000,
        ).real
        hint_exact = math.sqrt(math.pi) / (2.0 * abs(c)) * math.exp(-2.0 * c * c)
        assert abs(hint_q - hint_exact) < 1e-12

    # 2. Verify Part (b) ODE: u_bar''(x, s) - s * u_bar(x, s) + f(x) = 0
    f_ode = lambda x: math.cos(2.0 * x) + 1.0 / (1.0 + x * x)
    max_ode_err = 0.0
    h = 1e-3
    for s in [0.7, 2.5]:
        for x in [-2.3, 0.0, 1.4]:
            u0 = u_bar_from_kernel(f_ode, x, s)
            d2u = (
                -u_bar_from_kernel(f_ode, x - 2 * h, s)
                + 16 * u_bar_from_kernel(f_ode, x - h, s)
                - 30 * u0
                + 16 * u_bar_from_kernel(f_ode, x + h, s)
                - u_bar_from_kernel(f_ode, x + 2 * h, s)
            ) / (12 * h * h)
            res = abs(d2u - s * u0 + f_ode(x))
            max_ode_err = max(max_ode_err, res)
            assert res < 1e-8, f"ODE residual too large at x={x}, s={s}: {res}"

    # 3. Verify Part (b) heat kernel against exact analytical solutions
    # Test A: f(x) = cos(k x) => u(x, t) = e^{-k^2 t} cos(k x)
    max_cos_err = 0.0
    for k in [0.5, 1.7]:
        for x in [-2.0, 0.3, 1.5]:
            for t in [0.1, 0.7, 2.0]:
                u_num = u_from_kernel(lambda xi, k=k: math.cos(k * xi), x, t)
                u_ex = math.exp(-k * k * t) * math.cos(k * x)
                err = abs(u_num - u_ex)
                max_cos_err = max(max_cos_err, err)
                assert err < 1e-12

    # Test B: f(x) = exp(-beta x^2) => u(x, t) = (1 + 4 beta t)^{-1/2} exp(-beta x^2 / (1 + 4 beta t))
    max_gauss_err = 0.0
    for beta in [0.4, 1.8]:
        for x in [-1.5, 0.0, 2.2]:
            for t in [0.05, 0.6, 1.5]:
                u_num = u_from_kernel(lambda xi, b=beta: math.exp(-b * xi * xi), x, t)
                denom = 1.0 + 4.0 * beta * t
                u_ex = math.exp(-beta * x * x / denom) / math.sqrt(denom)
                err = abs(u_num - u_ex)
                max_gauss_err = max(max_gauss_err, err)
                assert err < 1e-12

    # Test C: Non-elementary bounded f(x) = tanh(x) + sin(x)/(1 + x^2) — verify u_xx = u_t and IC
    f_gen = lambda x: math.tanh(x) + math.sin(x) / (1.0 + x * x)
    max_pde_err = 0.0
    hx, ht = 1e-3, 1e-4
    for x in [-1.7, 0.2, 1.3]:
        for t in [0.2, 0.9]:
            u0 = u_from_kernel(f_gen, x, t)
            uxx = (
                -u_from_kernel(f_gen, x - 2 * hx, t)
                + 16 * u_from_kernel(f_gen, x - hx, t)
                - 30 * u0
                + 16 * u_from_kernel(f_gen, x + hx, t)
                - u_from_kernel(f_gen, x + 2 * hx, t)
            ) / (12 * hx * hx)
            ut = (
                u_from_kernel(f_gen, x, t - 2 * ht)
                - 8 * u_from_kernel(f_gen, x, t - ht)
                + 8 * u_from_kernel(f_gen, x, t + ht)
                - u_from_kernel(f_gen, x, t + 2 * ht)
            ) / (12 * ht)
            err = abs(uxx - ut)
            max_pde_err = max(max_pde_err, err)
            assert err < 1e-8, f"PDE residual too large at ({x}, {t}): {err}"

    # Verify initial condition u(x, t) -> f(x) as t -> 0^+
    max_ic_err = 0.0
    for x in [-2.0, -0.3, 0.8, 2.5]:
        err_ic = abs(u_from_kernel(f_gen, x, 1e-6) - f_gen(x))
        max_ic_err = max(max_ic_err, err_ic)
        assert err_ic < 1e-5

    print("IB/2018/P4/q14A verification PASSED")
    print(f"  max Part (a) Laplace error        = {max_laplace_err:.3e}")
    print(f"  max Part (b) ODE residual         = {max_ode_err:.3e}")
    print(f"  max cosine heat solution error    = {max_cos_err:.3e}")
    print(f"  max Gaussian heat solution error  = {max_gauss_err:.3e}")
    print(f"  max general PDE |u_xx - u_t|      = {max_pde_err:.3e}")
    print(f"  max IC error at t=1e-6            = {max_ic_err:.3e}")


if __name__ == "__main__":
    main()
