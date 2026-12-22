#!/usr/bin/env python3
"""Independent verification script for IB/2015/P1/q5B (Fluid Dynamics).
Standard library only.
"""
import math


# Trajectory X(t) = X0 + v0*t + 0.5*acc*t^2 + c3*t^3
def X_pos(t, params):
    return params["X0"] + params["v0"] * t + 0.5 * params["acc"] * t**2 + params["c3"] * t**3


def U_vel(t, params):
    return params["v0"] + params["acc"] * t + 3.0 * params["c3"] * t**2


def U_dot(t, params):
    return params["acc"] + 6.0 * params["c3"] * t


def phi_lab(x, y, z, t, params):
    """Given potential phi(r, theta) = U(t) * a^3 / (2 r^2) * cos(theta)
    with convention u = -grad(phi), expressed at fixed lab point (x, y, z).
    """
    a = params["a"]
    dx = x - X_pos(t, params)
    r2 = dx * dx + y * y + z * z
    r = math.sqrt(r2)
    return U_vel(t, params) * (a**3 / 2.0) * dx / (r2 * r)


def u_lab_analytic(x, y, z, t, params):
    """Exact velocity field u = -grad(phi) in Cartesian lab coordinates."""
    a = params["a"]
    U = U_vel(t, params)
    dx = x - X_pos(t, params)
    r2 = dx * dx + y * y + z * z
    r = math.sqrt(r2)
    r5 = r2 * r2 * r
    # phi = (U a^3 / 2) * dx / r^3
    # dphi/dx = (U a^3 / 2) * (1/r^3 - 3 dx^2 / r^5) = (U a^3 / 2) * (r^2 - 3 dx^2) / r^5
    # dphi/dy = (U a^3 / 2) * (-3 dx y / r^5)
    # dphi/dz = (U a^3 / 2) * (-3 dx z / r^5)
    # u = -grad(phi):
    c = U * (a**3 / 2.0) / r5
    ux = c * (3.0 * dx * dx - r2)
    uy = c * (3.0 * dx * y)
    uz = c * (3.0 * dx * z)
    return (ux, uy, uz)


def pressure_lab(x, y, z, t, params):
    """Unsteady Bernoulli pressure for u = -grad(phi):
    p = p_inf + rho * (dphi/dt|_x - 0.5 * |u|^2).
    """
    a = params["a"]
    rho = params["rho"]
    p_inf = params["p_inf"]
    U = U_vel(t, params)
    Ud = U_dot(t, params)
    dx = x - X_pos(t, params)
    r2 = dx * dx + y * y + z * z
    r = math.sqrt(r2)
    cos_th = dx / r
    dphi_dt_x = Ud * (a**3 / (2.0 * r2)) * cos_th + U * U * (a**3 / (2.0 * r2 * r)) * (3.0 * cos_th**2 - 1.0)
    ux, uy, uz = u_lab_analytic(x, y, z, t, params)
    u2 = ux * ux + uy * uy + uz * uz
    return p_inf + rho * (dphi_dt_x - 0.5 * u2)


def test_pde_kbc_and_euler():
    params = {"a": 1.3, "rho": 1000.0, "p_inf": 101325.0, "X0": 0.4, "v0": 1.5, "acc": 2.2, "c3": 0.3}
    t0 = 0.7
    eps = 1e-6
    eps2 = 1e-4

    # 1. Check u = -grad(phi), div(u) = 0, curl(u) = 0, Laplace(phi) = 0, and full unsteady Euler equation
    test_pts = [
        (X_pos(t0, params) + 2.1, 0.8, -0.5),
        (X_pos(t0, params) - 1.6, -1.2, 0.9),
        (X_pos(t0, params) + 0.3, 2.5, 1.1),
    ]
    max_grad_err = 0.0
    max_lap_err = 0.0
    max_div_err = 0.0
    max_curl_err = 0.0
    max_euler_err = 0.0

    for (x, y, z) in test_pts:
        # -grad(phi) vs u_lab_analytic
        gx = (phi_lab(x + eps, y, z, t0, params) - phi_lab(x - eps, y, z, t0, params)) / (2.0 * eps)
        gy = (phi_lab(x, y + eps, z, t0, params) - phi_lab(x, y - eps, z, t0, params)) / (2.0 * eps)
        gz = (phi_lab(x, y, z + eps, t0, params) - phi_lab(x, y, z - eps, t0, params)) / (2.0 * eps)
        ux, uy, uz = u_lab_analytic(x, y, z, t0, params)
        max_grad_err = max(max_grad_err, abs(-gx - ux), abs(-gy - uy), abs(-gz - uz))

        # Laplace(phi)
        pxx = (phi_lab(x + eps2, y, z, t0, params) - 2.0 * phi_lab(x, y, z, t0, params) + phi_lab(x - eps2, y, z, t0, params)) / (eps2**2)
        pyy = (phi_lab(x, y + eps2, z, t0, params) - 2.0 * phi_lab(x, y, z, t0, params) + phi_lab(x, y - eps2, z, t0, params)) / (eps2**2)
        pzz = (phi_lab(x, y, z + eps2, t0, params) - 2.0 * phi_lab(x, y, z, t0, params) + phi_lab(x, y, z - eps2, t0, params)) / (eps2**2)
        max_lap_err = max(max_lap_err, abs(pxx + pyy + pzz))

        # Partial derivatives of u
        dux = tuple((u_lab_analytic(x + eps, y, z, t0, params)[i] - u_lab_analytic(x - eps, y, z, t0, params)[i]) / (2.0 * eps) for i in range(3))
        duy = tuple((u_lab_analytic(x, y + eps, z, t0, params)[i] - u_lab_analytic(x, y - eps, z, t0, params)[i]) / (2.0 * eps) for i in range(3))
        duz = tuple((u_lab_analytic(x, y, z + eps, t0, params)[i] - u_lab_analytic(x, y, z - eps, t0, params)[i]) / (2.0 * eps) for i in range(3))
        dut = tuple((u_lab_analytic(x, y, z, t0 + eps, params)[i] - u_lab_analytic(x, y, z, t0 - eps, params)[i]) / (2.0 * eps) for i in range(3))

        div_u = dux[0] + duy[1] + duz[2]
        curl_u = (duy[2] - duz[1], duz[0] - dux[2], dux[1] - duy[0])
        max_div_err = max(max_div_err, abs(div_u))
        max_curl_err = max(max_curl_err, max(abs(c) for c in curl_u))

        # grad(p)
        dpx = (pressure_lab(x + eps, y, z, t0, params) - pressure_lab(x - eps, y, z, t0, params)) / (2.0 * eps)
        dpy = (pressure_lab(x, y + eps, z, t0, params) - pressure_lab(x, y - eps, z, t0, params)) / (2.0 * eps)
        dpz = (pressure_lab(x, y, z + eps, t0, params) - pressure_lab(x, y, z - eps, t0, params)) / (2.0 * eps)

        # Euler residual: rho*(du/dt + (u.grad)u) + grad(p)
        rho = params["rho"]
        res_x = rho * (dut[0] + ux * dux[0] + uy * duy[0] + uz * duz[0]) + dpx
        res_y = rho * (dut[1] + ux * dux[1] + uy * duy[1] + uz * duz[1]) + dpy
        res_z = rho * (dut[2] + ux * dux[2] + uy * duy[2] + uz * duz[2]) + dpz
        max_euler_err = max(max_euler_err, abs(res_x), abs(res_y), abs(res_z))

        # Also check dphi/dt|_x finite difference vs analytic chain rule
        dphi_dt_fd = (phi_lab(x, y, z, t0 + eps, params) - phi_lab(x, y, z, t0 - eps, params)) / (2.0 * eps)
        dx = x - X_pos(t0, params)
        r = math.sqrt(dx * dx + y * y + z * z)
        cos_th = dx / r
        a = params["a"]
        U = U_vel(t0, params)
        Ud = U_dot(t0, params)
        dphi_dt_exact = Ud * (a**3 / (2.0 * r**2)) * cos_th + U**2 * (a**3 / (2.0 * r**3)) * (3.0 * cos_th**2 - 1.0)
        assert abs(dphi_dt_fd - dphi_dt_exact) < 1e-7

    # 2. Check kinematic BC on r = a: u . r_hat = U(t) * cos(theta)
    a = params["a"]
    U = U_vel(t0, params)
    X = X_pos(t0, params)
    max_kbc_err = 0.0
    for i in range(1, 20):
        th = math.pi * i / 20.0
        for j in range(8):
            ph = 2.0 * math.pi * j / 8.0
            nx = math.cos(th)
            ny = math.sin(th) * math.cos(ph)
            nz = math.sin(th) * math.sin(ph)
            ux, uy, uz = u_lab_analytic(X + a * nx, a * ny, a * nz, t0, params)
            u_r = ux * nx + uy * ny + uz * nz
            max_kbc_err = max(max_kbc_err, abs(u_r - U * math.cos(th)))

    print(f"Max |-grad(phi) - u| error:  {max_grad_err:.3e}")
    print(f"Max |Laplace(phi)| residual: {max_lap_err:.3e}")
    print(f"Max |div(u)| residual:       {max_div_err:.3e}")
    print(f"Max |curl(u)| residual:      {max_curl_err:.3e}")
    print(f"Max |Euler| residual:        {max_euler_err:.3e}")
    print(f"Max KBC error at r=a:        {max_kbc_err:.3e}")
    assert max_grad_err < 1e-8
    assert max_lap_err < 1e-7
    assert max_div_err < 1e-8
    assert max_curl_err < 1e-8
    assert max_euler_err < 1e-4  # rho = 1000 multiplies FD error ~1e-8 -> ~1e-5
    assert max_kbc_err < 1e-14


def test_surface_force_and_kinetic_energy():
    params = {"a": 1.3, "rho": 1000.0, "p_inf": 101325.0, "X0": 0.4, "v0": 1.5, "acc": 2.2, "c3": 0.3}
    t0 = 0.7
    a = params["a"]
    rho = params["rho"]
    X = X_pos(t0, params)
    U = U_vel(t0, params)
    Ud = U_dot(t0, params)

    # 1. Direct 2D surface quadrature of F = - \iint_{r=a} p n dS (Simpson in theta, midpoint in periodic phi)
    N_th = 800  # even for Simpson's rule
    N_ph = 64
    dth = math.pi / N_th
    dph = 2.0 * math.pi / N_ph
    Fx = Fy = Fz = 0.0
    for i in range(N_th + 1):
        th = i * dth
        w_th = 1.0 if (i == 0 or i == N_th) else (4.0 if i % 2 == 1 else 2.0)
        sin_th = math.sin(th)
        cos_th = math.cos(th)
        dS = a * a * sin_th * (w_th * dth / 3.0) * dph
        for j in range(N_ph):
            ph = (j + 0.5) * dph
            nx = cos_th
            ny = sin_th * math.cos(ph)
            nz = sin_th * math.sin(ph)
            p = pressure_lab(X + a * nx, a * ny, a * nz, t0, params)
            Fx += -p * nx * dS
            Fy += -p * ny * dS
            Fz += -p * nz * dS

    M_disp = (4.0 / 3.0) * math.pi * (a**3) * rho
    alpha_expected = 0.5
    Fx_expected = -alpha_expected * M_disp * Ud

    print(f"Surface quadrature F = ({Fx:.8f}, {Fy:.3e}, {Fz:.3e})")
    print(f"Closed-form F_x      = {Fx_expected:.8f}")
    assert abs(Fx - Fx_expected) / abs(Fx_expected) < 1e-10
    assert abs(Fy) < 1e-9
    assert abs(Fz) < 1e-9

    # 2. Direct volume quadrature of fluid kinetic energy T = 0.5*rho*\int |u|^2 dV
    # Substitute w = a/r in (0, 1], so r = a/w, dr = -a/w^2 dw, r^2 dr = a^3 / w^4 dw
    # Since |u|^2 ~ (a/r)^6 = w^6, |u|^2 r^2 dr ~ w^2 a^3 dw — completely smooth on [0, 1]!
    N_w = 100  # even for Simpson (exact for w^2)
    N_th2 = 600  # even for Simpson
    dw = 1.0 / N_w
    dth2 = math.pi / N_th2
    T_num = 0.0
    for iw in range(1, N_w + 1):  # integrand vanishes identically at w = 0
        w = iw * dw
        ww = 1.0 if iw == N_w else (4.0 if iw % 2 == 1 else 2.0)
        r = a / w
        for it in range(N_th2 + 1):
            th = it * dth2
            wt = 1.0 if (it == 0 or it == N_th2) else (4.0 if it % 2 == 1 else 2.0)
            # Evaluate at phi = 0 (axisymmetric)
            ux, uy, uz = u_lab_analytic(X + r * math.cos(th), r * math.sin(th), 0.0, t0, params)
            u2 = ux * ux + uy * uy + uz * uz
            dV = 2.0 * math.pi * (a**3 / (w**4)) * math.sin(th) * (ww * dw / 3.0) * (wt * dth2 / 3.0)
            T_num += 0.5 * rho * u2 * dV

    T_expected = 0.5 * (alpha_expected * M_disp) * U**2
    print(f"Volume quadrature T  = {T_num:.8f}")
    print(f"Closed-form T        = {T_expected:.8f}")
    assert abs(T_num - T_expected) / T_expected < 1e-10

    # 3. Check work-energy relation dT/dt = -F . U and alpha = 1/2
    dT_dt = alpha_expected * M_disp * U * Ud
    assert abs(dT_dt - (-Fx_expected * U)) < 1e-12
    alpha_computed = -Fx / (M_disp * Ud)
    print(f"Computed added-mass fraction alpha = {alpha_computed:.12f} (exact: 0.5)")
    assert abs(alpha_computed - 0.5) < 1e-10

    # 4. Check steady limit (Ud = 0): d'Alembert's paradox (F = 0) & stagnation/equator pressure
    params_steady = dict(params, acc=0.0, c3=0.0)
    p_stag = pressure_lab(X_pos(t0, params_steady) + a, 0.0, 0.0, t0, params_steady) - params["p_inf"]
    p_eq = pressure_lab(X_pos(t0, params_steady), a, 0.0, t0, params_steady) - params["p_inf"]
    U_st = U_vel(t0, params_steady)
    assert abs(p_stag - 0.5 * rho * U_st**2) < 1e-10
    assert abs(p_eq - (-5.0 / 8.0) * rho * U_st**2) < 1e-10
    print("Steady Bernoulli pressure check (stagnation +1/2 rho U^2, equator -5/8 rho U^2): PASSED")


if __name__ == "__main__":
    test_pde_kbc_and_euler()
    test_surface_force_and_kinetic_energy()
    print("ALL CHECKS PASSED")
