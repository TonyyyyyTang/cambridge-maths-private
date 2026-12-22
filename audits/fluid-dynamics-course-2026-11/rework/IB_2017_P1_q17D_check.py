#!/usr/bin/env python3
"""Independent verification script for IB/2017/P1/q17D (Fluid Dynamics).

Checks:
1. Full 2D steady Navier-Stokes equations (x- and y-momentum, continuity) via
   finite differences for arbitrary (rho, g, h, mu, alpha, S, p0).
2. All boundary conditions: no-slip u(0)=0, pressure p(x,h)=p0, wind shear
   stress mu*u'(h) = -S, and global slab force balance tau_wall + S = rho*g*h*sin(alpha).
3. Volume flux Q = int_0^h u(y) dy by Simpson quadrature vs closed-form formula.
4. Part (c) zero-net-flux case S = (2/3)*rho*g*h*sin(alpha): exact cancellation
   of downslope and upslope lobes, zero at y = 2h/3, maximum at y = h/3, and
   surface speed u(h) = -3 * u_max.
5. Part (d) zero-wall-shear case S = rho*g*h*sin(alpha): sigma_xy(0)=0,
   u(y) = -(rho*g*sin(alpha)/(2*mu))*y^2 <= 0, and flux Q = -rho*g*h^3*sin(alpha)/(6*mu).
6. Limiting cases: S=0 (Nusselt film), alpha=0 (Couette flow), S=(1/2)rho*g*h*sin(alpha).
"""

import math


def simpson(f, a, b, n=200):
    assert n % 2 == 0
    dx = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4.0 if i % 2 == 1 else 2.0) * f(a + i * dx)
    return s * dx / 3.0


def pressure(x, y, rho, g, h, alpha, p0):
    return p0 + rho * g * (h - y) * math.cos(alpha)


def velocity_u(y, rho, g, h, mu, alpha, S):
    return (rho * g * math.sin(alpha) / (2.0 * mu)) * y * (2.0 * h - y) - (S / mu) * y


def flux_formula(rho, g, h, mu, alpha, S):
    return (rho * g * (h ** 3) * math.sin(alpha)) / (3.0 * mu) - (S * (h ** 2)) / (2.0 * mu)


def test_navier_stokes_and_bcs():
    rho = 1000.0
    g = 9.81
    h = 0.04
    mu = 0.012
    alpha = 0.37  # radians
    p0 = 101325.0
    eps = 1e-4
    eps2 = 1e-3

    for S in [0.0, 40.0, 95.0, 150.0, 220.0]:
        # Test PDE residuals at interior points (x, y)
        for x, y in [(0.0, 0.01), (1.3, 0.025), (-2.1, 0.035)]:
            # Continuity: du/dx + dv/dy = 0 (u independent of x, v = 0)
            # x-momentum: -dp/dx + mu * d^2u/dy^2 + rho*g*sin(alpha) = 0
            dp_dx = (
                pressure(x + eps, y, rho, g, h, alpha, p0)
                - pressure(x - eps, y, rho, g, h, alpha, p0)
            ) / (2.0 * eps)
            d2u_dy2 = (
                velocity_u(y + eps2, rho, g, h, mu, alpha, S)
                - 2.0 * velocity_u(y, rho, g, h, mu, alpha, S)
                + velocity_u(y - eps2, rho, g, h, mu, alpha, S)
            ) / (eps2 * eps2)
            res_x = -dp_dx + mu * d2u_dy2 + rho * g * math.sin(alpha)
            assert abs(res_x) < 1e-6, f"x-momentum residual {res_x}"

            # y-momentum: -dp/dy - rho*g*cos(alpha) = 0
            dp_dy = (
                pressure(x, y + eps, rho, g, h, alpha, p0)
                - pressure(x, y - eps, rho, g, h, alpha, p0)
            ) / (2.0 * eps)
            res_y = -dp_dy - rho * g * math.cos(alpha)
            assert abs(res_y) < 1e-5, f"y-momentum residual {res_y}"

        # Boundary conditions
        assert abs(velocity_u(0.0, rho, g, h, mu, alpha, S)) < 1e-15
        for x in [-1.0, 0.0, 5.2]:
            assert abs(pressure(x, h, rho, g, h, alpha, p0) - p0) < 1e-12

        # Free-surface shear stress: mu * u'(h) = -S (one-sided 2nd-order FD)
        du_dy_h = (
            3.0 * velocity_u(h, rho, g, h, mu, alpha, S)
            - 4.0 * velocity_u(h - eps, rho, g, h, mu, alpha, S)
            + velocity_u(h - 2.0 * eps, rho, g, h, mu, alpha, S)
        ) / (2.0 * eps)
        assert abs(mu * du_dy_h - (-S)) < 1e-7

        # Wall shear stress on rigid plane: tau_wall = mu * u'(0) = rho*g*h*sin(alpha) - S
        du_dy_0 = (
            -3.0 * velocity_u(0.0, rho, g, h, mu, alpha, S)
            + 4.0 * velocity_u(eps, rho, g, h, mu, alpha, S)
            - velocity_u(2.0 * eps, rho, g, h, mu, alpha, S)
        ) / (2.0 * eps)
        tau_wall = mu * du_dy_0
        expected_tau_wall = rho * g * h * math.sin(alpha) - S
        assert abs(tau_wall - expected_tau_wall) < 1e-7

        # Global control-volume force balance: tau_wall + S = rho * g * h * sin(alpha)
        assert abs((tau_wall + S) - rho * g * h * math.sin(alpha)) < 1e-7

        # Flux check via Simpson quadrature
        q_num = simpson(lambda yy: velocity_u(yy, rho, g, h, mu, alpha, S), 0.0, h)
        q_ana = flux_formula(rho, g, h, mu, alpha, S)
        assert abs(q_num - q_ana) < 1e-13 * max(1.0, abs(q_ana))

    print("PASS: Navier-Stokes PDEs, boundary conditions, force balance, and flux formula.")


def test_part_c_zero_flux():
    rho = 998.0
    g = 9.81
    h = 0.05
    mu = 0.02
    alpha = 0.52

    S_zero_flux = (2.0 / 3.0) * rho * g * h * math.sin(alpha)
    q_ana = flux_formula(rho, g, h, mu, alpha, S_zero_flux)
    q_num = simpson(lambda yy: velocity_u(yy, rho, g, h, mu, alpha, S_zero_flux), 0.0, h)
    q_scale = rho * g * (h ** 3) * math.sin(alpha) / mu
    assert abs(q_ana) < 1e-13 * q_scale
    assert abs(q_num) < 1e-13 * q_scale

    # Check velocity profile features for S = (2/3) rho g h sin(alpha)
    u = lambda yy: velocity_u(yy, rho, g, h, mu, alpha, S_zero_flux)
    u_scale = rho * g * (h ** 2) * math.sin(alpha) / mu
    assert abs(u(0.0)) < 1e-15
    assert abs(u(2.0 * h / 3.0)) < 1e-13 * u_scale

    # Maximum at y = h/3
    u_max = (rho * g * (h ** 2) * math.sin(alpha)) / (18.0 * mu)
    assert abs(u(h / 3.0) - u_max) < 1e-13 * u_scale
    eps = 1e-6
    du_at_peak = (u(h / 3.0 + eps) - u(h / 3.0 - eps)) / (2.0 * eps)
    assert abs(du_at_peak) < 1e-7 * (u_scale / h)

    # Surface speed u(h) = -3 * u_max
    assert abs(u(h) - (-3.0 * u_max)) < 1e-13 * u_scale

    # Positive lobe [0, 2h/3] and negative lobe [2h/3, h] equal and opposite
    q_pos = simpson(u, 0.0, 2.0 * h / 3.0)
    q_neg = simpson(u, 2.0 * h / 3.0, h)
    q_lobe_expected = 2.0 * rho * g * (h ** 3) * math.sin(alpha) / (81.0 * mu)
    assert abs(q_pos - q_lobe_expected) < 1e-13 * q_scale
    assert abs(q_neg + q_lobe_expected) < 1e-13 * q_scale

    # Sign check across both intervals
    for i in range(1, 20):
        y1 = (2.0 * h / 3.0) * (i / 20.0)
        assert u(y1) > 0.0
        y2 = (2.0 * h / 3.0) + (h / 3.0) * (i / 20.0)
        assert u(y2) < 0.0

    print("PASS: Part (c) zero-net-flux condition and reversing profile features.")


def test_part_d_zero_wall_shear():
    rho = 1000.0
    g = 9.81
    h = 0.03
    mu = 0.015
    alpha = 0.41

    S_zero_wall = rho * g * h * math.sin(alpha)
    u = lambda yy: velocity_u(yy, rho, g, h, mu, alpha, S_zero_wall)
    u_scale = rho * g * (h ** 2) * math.sin(alpha) / mu
    q_scale = u_scale * h

    # Check exact simplified formula u(y) = -(rho*g*sin(alpha)/(2*mu)) * y^2
    for i in range(0, 21):
        y = h * i / 20.0
        expected = -(rho * g * math.sin(alpha) / (2.0 * mu)) * (y ** 2)
        assert abs(u(y) - expected) < 1e-13 * u_scale
        if i > 0:
            assert u(y) < 0.0

    # Check zero slope at y = 0 (zero wall shear stress)
    eps = 1e-6
    du_dy_0 = (-3.0 * u(0.0) + 4.0 * u(eps) - u(2.0 * eps)) / (2.0 * eps)
    assert abs(mu * du_dy_0) < 1e-7 * S_zero_wall

    # Check flux Q = -rho*g*h^3*sin(alpha)/(6*mu)
    q_num = simpson(u, 0.0, h)
    q_expected = -(rho * g * (h ** 3) * math.sin(alpha)) / (6.0 * mu)
    assert abs(q_num - q_expected) < 1e-13 * q_scale
    assert abs(flux_formula(rho, g, h, mu, alpha, S_zero_wall) - q_expected) < 1e-13 * q_scale

    print("PASS: Part (d) zero wall shear stress S = rho*g*h*sin(alpha) and profile.")


def test_limiting_cases():
    rho, g, h, mu, alpha = 1000.0, 9.81, 0.02, 0.01, 0.3
    u_scale = rho * g * (h ** 2) * math.sin(alpha) / mu
    q_scale = u_scale * h
    # 1. S = 0: Nusselt falling film
    assert abs(flux_formula(rho, g, h, mu, alpha, 0.0) - rho * g * h ** 3 * math.sin(alpha) / (3.0 * mu)) < 1e-13 * q_scale
    # 2. alpha = 0: horizontal wind-driven Couette flow
    S = 12.0
    assert abs(velocity_u(h, rho, g, h, mu, 0.0, S) - (-S * h / mu)) < 1e-13 * (S * h / mu)
    assert abs(flux_formula(rho, g, h, mu, 0.0, S) - (-S * h ** 2 / (2.0 * mu))) < 1e-13 * (S * h ** 2 / mu)
    # 3. S = 0.5 * rho*g*h*sin(alpha): zero surface velocity u(h) = 0
    S_half = 0.5 * rho * g * h * math.sin(alpha)
    assert abs(velocity_u(h, rho, g, h, mu, alpha, S_half)) < 1e-13 * u_scale

    print("PASS: Limiting cases (Nusselt film, horizontal Couette, zero surface velocity).")


if __name__ == "__main__":
    test_navier_stokes_and_bcs()
    test_part_c_zero_flux()
    test_part_d_zero_wall_shear()
    test_limiting_cases()
    print("ALL CHECKS PASSED FOR IB/2017/P1/q17D.")
