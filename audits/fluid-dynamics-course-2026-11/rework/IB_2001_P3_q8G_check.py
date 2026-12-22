#!/usr/bin/env python3
"""Independent verification script for IB/2001/P3/q8G (line vortex near a rigid wall).

Standard-library-only Python 3 verification of:
1. Velocity potential phi, streamfunction psi, and complex potential w(z).
2. Laplace's equation, incompressibility, irrotationality, Cauchy-Riemann equations.
3. Impermeability BC v(x, 0) = 0 and far-field dipole decay O(r^-2).
4. Circulation integrals via numerical quadrature (enclosing vs non-enclosing loops).
5. Unsteady Bernoulli + momentum flux force on a small moving circle around the vortex
   (confirming force vanishes iff U = (kappa/(4*pi*b), 0)).
6. RK4 integration of vortex advection ODE vs analytical trajectory (a + kappa*t/(4*pi*b), b).
7. Unsteady Euler equation verification for the moving-vortex flow at t > 0.
"""

import cmath
import math


def phi_atan2(x, y, x0, y0, kappa):
    """Velocity potential using atan2 (anticlockwise circulation = kappa)."""
    theta1 = math.atan2(y - y0, x - x0)
    theta2 = math.atan2(y + y0, x - x0)
    return (kappa / (2.0 * math.pi)) * (theta1 - theta2)


def phi_complex(x, y, x0, y0, kappa):
    """Velocity potential from complex potential w(z) = -i*kappa/(2*pi) * ln((z-z0)/(z-z0bar))."""
    z = complex(x, y)
    z0 = complex(x0, y0)
    z0bar = complex(x0, -y0)
    w = (-1j * kappa / (2.0 * math.pi)) * cmath.log((z - z0) / (z - z0bar))
    return w.real


def psi_exact(x, y, x0, y0, kappa):
    """Streamfunction psi = Im(w(z)) = -kappa/(4*pi) * ln(r1^2 / r2^2)."""
    r1_sq = (x - x0) ** 2 + (y - y0) ** 2
    r2_sq = (x - x0) ** 2 + (y + y0) ** 2
    return -(kappa / (4.0 * math.pi)) * math.log(r1_sq / r2_sq)


def vel_exact(x, y, x0, y0, kappa):
    """Exact velocity components (u, v) = grad(phi)."""
    dx = x - x0
    r1_sq = dx * dx + (y - y0) ** 2
    r2_sq = dx * dx + (y + y0) ** 2
    u = (kappa / (2.0 * math.pi)) * (-(y - y0) / r1_sq + (y + y0) / r2_sq)
    v = (kappa / (2.0 * math.pi)) * (dx / r1_sq - dx / r2_sq)
    return u, v


def vel_simplified(x, y, x0, y0, kappa):
    """Simplified rational form of (u, v)."""
    dx = x - x0
    r1_sq = dx * dx + (y - y0) ** 2
    r2_sq = dx * dx + (y + y0) ** 2
    denom = r1_sq * r2_sq
    u = (kappa * y0 / math.pi) * (dx * dx - y * y + y0 * y0) / denom
    v = (2.0 * kappa * y0 / math.pi) * (dx * y) / denom
    return u, v


def vel_image(x, y, x0, y0, kappa):
    """Velocity induced solely by the image vortex of strength -kappa at (x0, -y0)."""
    dx = x - x0
    r2_sq = dx * dx + (y + y0) ** 2
    u = (kappa / (2.0 * math.pi)) * (y + y0) / r2_sq
    v = -(kappa / (2.0 * math.pi)) * dx / r2_sq
    return u, v


def check_pde_and_forms():
    """Check phi forms, gradient, Laplace, irrotationality, Cauchy-Riemann."""
    params = [
        (1.3, 0.8, 2.5),
        (-0.7, 2.1, -3.4),
        (0.0, 1.5, 1.0),
    ]
    h = 1e-6
    for a, b, kappa in params:
        test_pts = [
            (a + 0.5, b + 0.7),
            (a - 1.2, 0.3 * b),
            (a + 2.3, 2.4 * b),
            (a - 0.4, b + 1.8),
        ]
        for x, y in test_pts:
            # 1. Compare atan2 and complex log forms (modulo kappa)
            p1 = phi_atan2(x, y, a, b, kappa)
            p2 = phi_complex(x, y, a, b, kappa)
            diff = (p1 - p2) / kappa
            assert abs(diff - round(diff)) < 1e-12, f"phi mismatch: {p1} vs {p2}"

            # 2. Compare rational and two-vortex velocity formulas
            u_ex, v_ex = vel_exact(x, y, a, b, kappa)
            u_s, v_s = vel_simplified(x, y, a, b, kappa)
            assert abs(u_ex - u_s) < 1e-13 and abs(v_ex - v_s) < 1e-13

            # 3. Finite-difference gradient of phi matches (u, v)
            phi_x = (phi_atan2(x + h, y, a, b, kappa) - phi_atan2(x - h, y, a, b, kappa)) / (2 * h)
            phi_y = (phi_atan2(x, y + h, a, b, kappa) - phi_atan2(x, y - h, a, b, kappa)) / (2 * h)
            assert abs(phi_x - u_ex) < 1e-8, f"phi_x mismatch: {phi_x} vs {u_ex}"
            assert abs(phi_y - v_ex) < 1e-8, f"phi_y mismatch: {phi_y} vs {v_ex}"

            # 4. Also check local single-arctan formula grad: -kappa/(2*pi) * atan(2*b*(x-a)/((x-a)^2+y^2-b^2))
            def phi_single_atan(px, py):
                dx = px - a
                return -(kappa / (2.0 * math.pi)) * math.atan(2.0 * b * dx / (dx * dx + py * py - b * b))

            # Avoid circle (x-a)^2 + y^2 = b^2 where argument blows up
            if abs((x - a) ** 2 + y * y - b * b) > 0.05:
                sa_x = (phi_single_atan(x + h, y) - phi_single_atan(x - h, y)) / (2 * h)
                sa_y = (phi_single_atan(x, y + h) - phi_single_atan(x, y - h)) / (2 * h)
                assert abs(sa_x - u_ex) < 1e-8, f"single atan x-deriv mismatch: {sa_x} vs {u_ex}"
                assert abs(sa_y - v_ex) < 1e-8, f"single atan y-deriv mismatch: {sa_y} vs {v_ex}"

            # 5. Cauchy-Riemann with streamfunction: u = psi_y, v = -psi_x
            psi_x = (psi_exact(x + h, y, a, b, kappa) - psi_exact(x - h, y, a, b, kappa)) / (2 * h)
            psi_y = (psi_exact(x, y + h, a, b, kappa) - psi_exact(x, y - h, a, b, kappa)) / (2 * h)
            assert abs(psi_y - u_ex) < 1e-8
            assert abs(-psi_x - v_ex) < 1e-8

            # 6. Incompressibility div(u) = 0 and irrotationality curl(u) = 0
            ux = (vel_exact(x + h, y, a, b, kappa)[0] - vel_exact(x - h, y, a, b, kappa)[0]) / (2 * h)
            vy = (vel_exact(x, y + h, a, b, kappa)[1] - vel_exact(x, y - h, a, b, kappa)[1]) / (2 * h)
            vx = (vel_exact(x + h, y, a, b, kappa)[1] - vel_exact(x - h, y, a, b, kappa)[1]) / (2 * h)
            uy = (vel_exact(x, y + h, a, b, kappa)[0] - vel_exact(x, y - h, a, b, kappa)[0]) / (2 * h)
            assert abs(ux + vy) < 1e-8, f"div u = {ux + vy}"
            assert abs(vx - uy) < 1e-8, f"curl u = {vx - uy}"

            # 7. Laplace's equation nabla^2 phi = 0 directly
            h2 = 1e-4
            p0 = phi_atan2(x, y, a, b, kappa)
            lap = (
                phi_atan2(x + h2, y, a, b, kappa)
                + phi_atan2(x - h2, y, a, b, kappa)
                + phi_atan2(x, y + h2, a, b, kappa)
                + phi_atan2(x, y - h2, a, b, kappa)
                - 4.0 * p0
            ) / (h2 * h2)
            assert abs(lap) < 1e-5, f"Laplacian residual = {lap}"

    print("[PASS] Potential forms, gradient, Cauchy-Riemann, div=0, curl=0, Laplace=0")


def check_boundary_and_farfield():
    """Check impermeability at y=0 and O(r^-2) dipole decay at infinity."""
    a, b, kappa = 1.2, 0.9, 3.1
    h = 1e-6
    for x in [-10.0, -1.5, 0.0, a, a + 0.3, 5.7, 20.0]:
        u, v = vel_exact(x, 0.0, a, b, kappa)
        assert abs(v) < 1e-15, f"v(x,0) = {v}"
        assert abs(psi_exact(x, 0.0, a, b, kappa)) < 1e-15
        # Check tangential wall velocity u(x,0) = kappa*b / (pi*((x-a)^2 + b^2))
        u_wall = kappa * b / (math.pi * ((x - a) ** 2 + b * b))
        assert abs(u - u_wall) < 1e-14
        # One-sided / central finite difference for dphi/dy at y=0
        dphi_dy = (phi_atan2(x, h, a, b, kappa) - phi_atan2(x, -h, a, b, kappa)) / (2 * h)
        assert abs(dphi_dy) < 1e-9

    # Far-field dipole scaling: r^2 * |u| -> |kappa| * b / pi as r -> inf
    expected_dipole = abs(kappa) * b / math.pi
    for angle in [0.1, 0.5, 1.0, 1.57, 2.3, 3.0]:
        R = 1e4
        x = R * math.cos(angle)
        y = R * math.sin(angle)
        u, v = vel_exact(x, y, a, b, kappa)
        speed = math.hypot(u, v)
        assert abs(R * R * speed - expected_dipole) / expected_dipole < 1e-3

    print("[PASS] Wall impermeability v(x,0)=0, psi(x,0)=0, and O(r^-2) far-field decay")


def check_circulation_integrals():
    """Check circulation by trapezoidal quadrature around circles in y > 0."""
    a, b, kappa = 0.7, 1.4, 2.8
    N = 4000

    def line_integral_circle(cx, cy, rad):
        total = 0.0
        dth = 2.0 * math.pi / N
        for i in range(N):
            th = i * dth
            x = cx + rad * math.cos(th)
            y = cy + rad * math.sin(th)
            u, v = vel_exact(x, y, a, b, kappa)
            dx_dth = -rad * math.sin(th)
            dy_dth = rad * math.cos(th)
            total += (u * dx_dth + v * dy_dth) * dth
        return total

    # Enclosing circle (strictly in y > 0)
    gamma_in = line_integral_circle(a + 0.1, b - 0.05, 0.5)
    assert abs(gamma_in - kappa) < 1e-11, f"Circulation enclosing vortex: {gamma_in} vs {kappa}"

    # Non-enclosing circle in y > 0
    gamma_out = line_integral_circle(a + 2.0, b + 0.5, 0.6)
    assert abs(gamma_out) < 1e-11, f"Circulation not enclosing vortex: {gamma_out}"

    print(f"[PASS] Circulation quadrature: enclosing={gamma_in:.12f} (exact {kappa}), non-enclosing={gamma_out:.2e}")


def check_force_free_condition_and_trajectory():
    """Verify unsteady Bernoulli + momentum flux force vanishes iff U = u_img(x0, y0),
    and check RK4 trajectory integration against exact solution."""
    a, b, kappa, rho = 1.5, 0.85, 3.7, 1.2
    u_img0, v_img0 = vel_image(a, b, a, b, kappa)
    assert abs(u_img0 - kappa / (4.0 * math.pi * b)) < 1e-15
    assert abs(v_img0) < 1e-15

    # Numerical check of total force on a small circle C_eps around (a, b) moving at velocity (Ux, Uy)
    # Using unsteady Bernoulli: p/rho = -dphi/dt - 0.5*|u|^2 (with dphi/dt for vortex moving at (Ux, Uy)
    # and its image moving at (Ux, -Uy) to preserve the wall BC instantaneously).
    eps = 1e-4
    N = 2000
    dt_fd = 1e-7

    def total_force_on_core(Ux, Uy):
        fx = 0.0
        fy = 0.0
        dth = 2.0 * math.pi / N
        for i in range(N):
            th = i * dth
            nx, ny = math.cos(th), math.sin(th)
            x = a + eps * nx
            y = b + eps * ny
            u, v = vel_exact(x, y, a, b, kappa)
            # Compute dphi/dt at fixed (x, y) as vortex moves with (Ux, Uy) and image with (Ux, -Uy)
            # dphi/dt = -(Ux * d/dx0 + Uy * d/dy0) phi_real - (Ux * d/dx0 - Uy * d/dy0) phi_img
            # Equivalently finite-difference phi(x, y; a + Ux*t, b + Uy*t) wrt t!
            def phi_moving(tau):
                return phi_atan2(x, y, a + Ux * tau, b + Uy * tau, kappa)

            # Handle possible 2*pi branch jump if on branch cut (avoid by using angle increment)
            dp = phi_moving(dt_fd) - phi_moving(-dt_fd)
            # unwrap modulo kappa
            dp -= kappa * round(dp / kappa)
            dphi_dt = dp / (2.0 * dt_fd)

            p = rho * (-dphi_dt - 0.5 * (u * u + v * v))
            # Force by exterior fluid on fluid inside C_eps:
            # F = -oint p n ds - rho oint u ((u - U).n) ds
            un_rel = (u - Ux) * nx + (v - Uy) * ny
            ds = eps * dth
            fx += (-p * nx - rho * u * un_rel) * ds
            fy += (-p * ny - rho * v * un_rel) * ds
        return fx, fy

    # Check Kutta-Joukowski formula: F = -rho * kappa * e_z x (u_img - U) = rho * kappa * (v_img - Uy, Ux - u_img)
    for Ux, Uy in [(0.0, 0.0), (1.2, -0.7), (u_img0, v_img0)]:
        fx, fy = total_force_on_core(Ux, Uy)
        fx_pred = rho * kappa * (v_img0 - Uy)
        fy_pred = rho * kappa * (Ux - u_img0)
        assert abs(fx - fx_pred) < 1e-4, f"Fx mismatch for U=({Ux},{Uy}): {fx} vs {fx_pred}"
        assert abs(fy - fy_pred) < 1e-4, f"Fy mismatch for U=({Ux},{Uy}): {fy} vs {fy_pred}"

    fx0, fy0 = total_force_on_core(u_img0, v_img0)
    assert math.hypot(fx0, fy0) < 1e-5, f"Non-zero force at advection velocity: ({fx0}, {fy0})"

    # RK4 integration of dx0/dt = u_img(x0, y0), dy0/dt = v_img(x0, y0)
    def rhs(state):
        x0, y0 = state
        return vel_image(x0, y0, x0, y0, kappa)

    t = 0.0
    dt = 0.01
    steps = 500
    x0, y0 = a, b
    for _ in range(steps):
        k1x, k1y = rhs((x0, y0))
        k2x, k2y = rhs((x0 + 0.5 * dt * k1x, y0 + 0.5 * dt * k1y))
        k3x, k3y = rhs((x0 + 0.5 * dt * k2x, y0 + 0.5 * dt * k2y))
        k4x, k4y = rhs((x0 + dt * k3x, y0 + dt * k3y))
        x0 += (dt / 6.0) * (k1x + 2 * k2x + 2 * k3x + k4x)
        y0 += (dt / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y)
        t += dt

    x0_exact = a + kappa * t / (4.0 * math.pi * b)
    y0_exact = b
    assert abs(x0 - x0_exact) < 1e-12
    assert abs(y0 - y0_exact) < 1e-12

    print(
        f"[PASS] Force-free condition & RK4 trajectory at t={t:.2f}: "
        f"({x0:.10f}, {y0:.10f}) == exact ({x0_exact:.10f}, {y0_exact:.10f})"
    )


def check_unsteady_euler():
    """Verify full unsteady Euler equation du/dt + (u.grad)u = -grad(p/rho) at t > 0."""
    a, b, kappa = 0.5, 1.1, 2.2
    U = kappa / (4.0 * math.pi * b)
    t = 1.7
    h = 1e-6

    def x0_of_t(tau):
        return a + U * tau

    def p_over_rho(x, y, tau):
        x0 = x0_of_t(tau)
        u, v = vel_exact(x, y, x0, b, kappa)
        # Since phi(x,y,t) = phi_0(x - U*t, y), dphi/dt = -U * dphi/dx = -U * u
        dphi_dt = -U * u
        return -dphi_dt - 0.5 * (u * u + v * v)

    for x, y in [(x0_of_t(t) + 0.9, 0.6), (x0_of_t(t) - 1.3, 2.1)]:
        x0 = x0_of_t(t)
        u, v = vel_exact(x, y, x0, b, kappa)
        du_dt = (vel_exact(x, y, x0_of_t(t + h), b, kappa)[0] - vel_exact(x, y, x0_of_t(t - h), b, kappa)[0]) / (2 * h)
        dv_dt = (vel_exact(x, y, x0_of_t(t + h), b, kappa)[1] - vel_exact(x, y, x0_of_t(t - h), b, kappa)[1]) / (2 * h)
        du_dx = (vel_exact(x + h, y, x0, b, kappa)[0] - vel_exact(x - h, y, x0, b, kappa)[0]) / (2 * h)
        du_dy = (vel_exact(x, y + h, x0, b, kappa)[0] - vel_exact(x, y - h, x0, b, kappa)[0]) / (2 * h)
        dv_dx = (vel_exact(x + h, y, x0, b, kappa)[1] - vel_exact(x - h, y, x0, b, kappa)[1]) / (2 * h)
        dv_dy = (vel_exact(x, y + h, x0, b, kappa)[1] - vel_exact(x, y - h, x0, b, kappa)[1]) / (2 * h)
        dp_dx = (p_over_rho(x + h, y, t) - p_over_rho(x - h, y, t)) / (2 * h)
        dp_dy = (p_over_rho(x, y + h, t) - p_over_rho(x, y - h, t)) / (2 * h)

        res_x = du_dt + u * du_dx + v * du_dy + dp_dx
        res_y = dv_dt + u * dv_dx + v * dv_dy + dp_dy
        assert abs(res_x) < 1e-7, f"Euler x residual = {res_x}"
        assert abs(res_y) < 1e-7, f"Euler y residual = {res_y}"

    print("[PASS] Full unsteady Euler equation satisfied at t > 0")


if __name__ == "__main__":
    check_pde_and_forms()
    check_boundary_and_farfield()
    check_circulation_integrals()
    check_force_free_condition_and_trajectory()
    check_unsteady_euler()
    print("ALL CHECKS PASSED FOR IB/2001/P3/q8G")
