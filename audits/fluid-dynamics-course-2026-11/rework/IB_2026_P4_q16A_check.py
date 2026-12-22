#!/usr/bin/env python3
"""Independent verification script for IB/2026/P4/q16A (Rotating shallow-water equations).
Uses Python standard library only.
"""
import math

# Physical parameters (chosen generically to avoid accidental cancellations)
RHO = 1.3
G = 9.81
OMEGA = 0.75
F = 2.0 * OMEGA


def test_fields(x, y):
    """Smooth generic 2D fields (u, v, h) with h > 0 everywhere."""
    u = 0.4 * math.sin(1.2 * x + 0.3 * y) + 0.25 * math.cos(0.7 * y - 0.5 * x)
    v = -0.35 * math.cos(0.9 * x - 0.6 * y) + 0.3 * math.sin(1.1 * y + 0.2 * x)
    h = 2.5 + 0.4 * math.sin(0.8 * x + 0.5 * y) + 0.3 * math.cos(1.3 * x - 0.4 * y)
    return u, v, h


def grad(func, x, y, eps=1e-6):
    """4th-order central finite difference partial derivatives (df/dx, df/dy)."""
    def d1(f_m2, f_m1, f_p1, f_p2):
        return (f_m2 - 8.0 * f_m1 + 8.0 * f_p1 - f_p2) / (12.0 * eps)

    fx = d1(func(x - 2 * eps, y), func(x - eps, y), func(x + eps, y), func(x + 2 * eps, y))
    fy = d1(func(x, y - 2 * eps), func(x, y - eps), func(x, y + eps), func(x, y + 2 * eps))
    return fx, fy


def swe_time_derivatives(fields, x, y, eps=1e-6):
    """Compute (u_t, v_t, h_t) directly from the shallow-water equations in part (a)."""
    u, v, h = fields(x, y)
    ux, uy = grad(lambda X, Y: fields(X, Y)[0], x, y, eps)
    vx, vy = grad(lambda X, Y: fields(X, Y)[1], x, y, eps)
    hx, hy = grad(lambda X, Y: fields(X, Y)[2], x, y, eps)

    # Momentum: u_t + u u_x + v u_y - f v = -g h_x
    #           v_t + u v_x + v v_y + f u = -g h_y
    ut = -(u * ux + v * uy) + F * v - G * hx
    vt = -(u * vx + v * vy) - F * u - G * hy
    # Continuity: h_t + (h u)_x + (h v)_y = 0
    ht = -(u * hx + v * hy + h * (ux + vy))
    return ut, vt, ht


def check_potential_vorticity():
    """Part (b): Verify Dq/Dt = 0 directly from the SWEs at multiple points."""
    # Optimal step sizes for nested 4th-order central differences: h^4 ~ 1e-12, eps_mach/h^2 ~ 1e-10
    eps_in = 1e-3
    eps_out = 1e-3

    def zeta(x, y):
        _, uy = grad(lambda X, Y: test_fields(X, Y)[0], x, y, eps_in)
        vx, _ = grad(lambda X, Y: test_fields(X, Y)[1], x, y, eps_in)
        return vx - uy

    def q_val(x, y):
        _, _, h = test_fields(x, y)
        return (zeta(x, y) + F) / h

    def zeta_t(x, y):
        # d(zeta)/dt = d(v_t)/dx - d(u_t)/dy
        vtx, _ = grad(lambda X, Y: swe_time_derivatives(test_fields, X, Y, eps_in)[1], x, y, eps_out)
        _, uty = grad(lambda X, Y: swe_time_derivatives(test_fields, X, Y, eps_in)[0], x, y, eps_out)
        return vtx - uty

    test_points = [(0.3, 0.7), (1.5, -0.8), (-1.1, 2.2), (2.4, 1.9)]
    max_res = 0.0
    for x, y in test_points:
        u, v, h = test_fields(x, y)
        _, _, ht = swe_time_derivatives(test_fields, x, y, eps_in)
        z = zeta(x, y)
        zt = zeta_t(x, y)
        # q_t = (zeta_t * h - (zeta + f) * h_t) / h^2
        qt = (zt * h - (z + F) * ht) / (h * h)
        qx, qy = grad(q_val, x, y, eps_out)
        DqDt = qt + u * qx + v * qy
        max_res = max(max_res, abs(DqDt))

    assert max_res < 1e-9, f"Dq/Dt residual too large: {max_res}"
    print(f"[PASS] Part (b) PV conservation: max |Dq/Dt| = {max_res:.3e}")


def check_local_energy_conservation():
    """Part (c)(i): Verify dE/dt + div(J) = 0 with J = rho*h*(0.5*|u|^2 + g*h)*u."""
    def energy_flux(x, y):
        u, v, h = test_fields(x, y)
        head = 0.5 * (u * u + v * v) + G * h
        return RHO * h * head * u, RHO * h * head * v

    def wrong_flux(x, y):
        # Deliberately wrong flux using 0.5*g*h instead of g*h (omitting pressure work)
        u, v, h = test_fields(x, y)
        e_dens = 0.5 * RHO * h * (u * u + v * v) + 0.5 * RHO * G * h * h
        return e_dens * u, e_dens * v

    test_points = [(0.3, 0.7), (1.5, -0.8), (-1.1, 2.2), (2.4, 1.9)]
    max_res = 0.0
    max_wrong = 0.0
    for x, y in test_points:
        u, v, h = test_fields(x, y)
        ut, vt, ht = swe_time_derivatives(test_fields, x, y)
        Et = 0.5 * RHO * ht * (u * u + v * v) + RHO * h * (u * ut + v * vt) + RHO * G * h * ht
        Jx_x, _ = grad(lambda X, Y: energy_flux(X, Y)[0], x, y)
        _, Jy_y = grad(lambda X, Y: energy_flux(X, Y)[1], x, y)
        res = Et + Jx_x + Jy_y
        max_res = max(max_res, abs(res))

        Wx_x, _ = grad(lambda X, Y: wrong_flux(X, Y)[0], x, y)
        _, Wy_y = grad(lambda X, Y: wrong_flux(X, Y)[1], x, y)
        max_wrong = max(max_wrong, abs(Et + Wx_x + Wy_y))

    assert max_res < 1e-8, f"Local energy conservation residual too large: {max_res}"
    assert max_wrong > 1.0, f"Wrong flux unexpectedly gave small residual: {max_wrong}"
    print(f"[PASS] Part (c)(i) local energy conservation: max |dE/dt + div J| = {max_res:.3e} (wrong flux without pressure work: {max_wrong:.3e})")


def check_depth_integrals():
    """Verify E and J equal depth integrals of 3D energy density and energy+pressure flux."""
    u, v, h = 1.7, -0.9, 3.2
    u2 = u * u + v * v
    N = 1000
    dz = h / N
    E_int = 0.0
    Jx_int = 0.0
    for i in range(N):
        z = (i + 0.5) * dz  # midpoint rule
        ke = 0.5 * RHO * u2
        pe = RHO * G * z
        p_excess = RHO * G * (h - z)
        E_int += (ke + pe) * dz
        Jx_int += (ke + pe + p_excess) * u * dz

    E_formula = 0.5 * RHO * h * u2 + 0.5 * RHO * G * h * h
    Jx_formula = RHO * h * (0.5 * u2 + G * h) * u
    err_E = abs(E_int - E_formula)
    err_J = abs(Jx_int - Jx_formula)
    assert err_E < 1e-10 and err_J < 1e-10
    print(f"[PASS] Depth integrals match E (err={err_E:.3e}) and J (err={err_J:.3e})")


def check_global_conservation_and_rest_state():
    """Part (c)(ii) & (iii): Closed basin d/dt int E dA = 0 and E_init > E_rest."""
    Lx, Ly = 2.0, 1.5

    def basin_fields(x, y):
        # Satisfies u.n = 0 on x=0, Lx and y=0, Ly
        u = math.sin(math.pi * x / Lx) * (0.6 + 0.4 * math.cos(math.pi * y / Ly))
        v = math.sin(math.pi * y / Ly) * (-0.5 + 0.3 * math.cos(2.0 * math.pi * x / Lx))
        h = 2.0 + 0.3 * math.cos(math.pi * x / Lx) * math.cos(math.pi * y / Ly) + 0.15 * math.sin(math.pi * x / Lx)
        return u, v, h

    # Composite 2D Simpson's rule (4th order accurate)
    Nx, Ny = 120, 120  # even
    dx, dy = Lx / Nx, Ly / Ny

    def simpson_weight(idx, n):
        if idx == 0 or idx == n:
            return 1.0
        return 4.0 if (idx % 2 == 1) else 2.0

    dEt_int = 0.0
    dht_int = 0.0
    for i in range(Nx + 1):
        x = i * dx
        wx = simpson_weight(i, Nx) * dx / 3.0
        for j in range(Ny + 1):
            y = j * dy
            wy = simpson_weight(j, Ny) * dy / 3.0
            u, v, h = basin_fields(x, y)
            ut, vt, ht = swe_time_derivatives(basin_fields, x, y)
            Et = 0.5 * RHO * ht * (u * u + v * v) + RHO * h * (u * ut + v * vt) + RHO * G * h * ht
            dEt_int += Et * wx * wy
            dht_int += ht * wx * wy

    assert abs(dEt_int) < 1e-7, f"Global dE/dt not zero: {dEt_int}"
    assert abs(dht_int) < 1e-7, f"Global dh/dt not zero: {dht_int}"
    print(f"[PASS] Part (c)(ii) closed basin (Simpson): d/dt int E dA = {dEt_int:.3e}, d/dt int h dA = {dht_int:.3e}")

    # Part (c)(iii): localized Gaussian bump (nonzero net excess volume) and dipole (zero net excess volume)
    H = 2.0
    A_area = Lx * Ly
    for label, eta0 in [
        ("Gaussian bump (V != 0)", lambda x, y: 0.4 * math.exp(-((x - 1.0) ** 2 + (y - 0.75) ** 2) / 0.08)),
        ("Dipole (V = 0)", lambda x, y: 0.4 * (x - 1.0) * math.exp(-((x - 1.0) ** 2 + (y - 0.75) ** 2) / 0.08)),
    ]:
        vol = 0.0
        E_init = 0.0
        for i in range(Nx):
            x = (i + 0.5) * dx
            for j in range(Ny):
                y = (j + 0.5) * dy
                h0 = H + eta0(x, y)
                vol += h0 * dx * dy
                E_init += 0.5 * RHO * G * h0 * h0 * dx * dy
        H_bar = vol / A_area
        E_rest = 0.5 * RHO * G * H_bar * H_bar * A_area

        var_int = 0.0
        for i in range(Nx):
            x = (i + 0.5) * dx
            for j in range(Ny):
                y = (j + 0.5) * dy
                h0 = H + eta0(x, y)
                var_int += 0.5 * RHO * G * (h0 - H_bar) ** 2 * dx * dy

        diff = E_init - E_rest
        assert diff > 0.0
        assert abs(diff - var_int) < 1e-12
        print(f"[PASS] Part (c)(iii) {label}: E_init - E_rest = {diff:.6f} == 0.5*rho*g*int(h0-Hbar)^2 dA (err={abs(diff-var_int):.3e})")


def check_nonlinear_vortex():
    """Exact steady axisymmetric nonlinear gradient-wind vortex check."""
    # Choose azimuthal velocity v_theta(r) = V0 * (r/R0) * exp(-(r/R0)^2)
    # Balance: g * h'(r) = f * v_theta + v_theta^2 / r
    # Integrate analytically:
    # int f * V0*(r/R0)*exp(-r^2/R0^2) dr = -0.5 * f * V0 * R0 * exp(-r^2/R0^2)
    # int (V0^2/R0^2) * r * exp(-2 r^2/R0^2) dr = -0.25 * V0^2 * exp(-2 r^2/R0^2)
    V0 = 0.8
    R0 = 1.5
    H_inf = 3.0

    def vortex_fields(x, y):
        r2 = x * x + y * y
        s = r2 / (R0 * R0)
        omega_r = (V0 / R0) * math.exp(-s)  # v_theta / r
        u = -omega_r * y
        v = omega_r * x
        h = H_inf - (0.5 * F * V0 * R0 * math.exp(-s) + 0.25 * V0 * V0 * math.exp(-2.0 * s)) / G
        return u, v, h

    max_tend = 0.0
    for x, y in [(0.8, 0.5), (-1.2, 0.9), (0.3, -1.7)]:
        ut, vt, ht = swe_time_derivatives(vortex_fields, x, y)
        max_tend = max(max_tend, abs(ut), abs(vt), abs(ht))
    assert max_tend < 1e-8, f"Nonlinear vortex residual too large: {max_tend}"
    print(f"[PASS] Exact nonlinear axisymmetric vortex steady solution: max |u_t, v_t, h_t| = {max_tend:.3e}")


if __name__ == "__main__":
    check_potential_vorticity()
    check_local_energy_conservation()
    check_depth_integrals()
    check_global_conservation_and_rest_state()
    check_nonlinear_vortex()
    print("ALL CHECKS PASSED FOR IB/2026/P4/q16A")
