#!/usr/bin/env python3
"""Independent verification script for IB/2005/P1/q5E (stdlib only)."""

import math


def u_field(x, y, t):
    return (x + math.sin(t), -y)


def psi(x, y, t):
    return (x + math.sin(t)) * y


def path_exact(t, x0):
    x = (x0 + 0.5) * math.exp(t) - 0.5 * (math.sin(t) + math.cos(t))
    y = math.exp(-t)
    return (x, y)


def rk4_integrate(x0, y0, t_end, steps=20000):
    dt = t_end / steps
    x, y, t = x0, y0, 0.0
    for _ in range(steps):
        u1, v1 = u_field(x, y, t)
        u2, v2 = u_field(x + 0.5 * dt * u1, y + 0.5 * dt * v1, t + 0.5 * dt)
        u3, v3 = u_field(x + 0.5 * dt * u2, y + 0.5 * dt * v2, t + 0.5 * dt)
        u4, v4 = u_field(x + dt * u3, y + dt * v3, t + dt)
        x += (dt / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4)
        y += (dt / 6.0) * (v1 + 2.0 * v2 + 2.0 * v3 + v4)
        t += dt
    return (x, y)


def main():
    eps_x = 1e-4
    eps_t = 1e-5

    # 1. Check incompressibility and streamfunction definitions via finite differences
    test_points = [
        (0.3, -1.7, 0.0),
        (-2.5, 4.1, math.pi / 2.0),
        (1.2, 0.8, 1.37),
        (-1.0, 0.0, math.pi / 2.0),
    ]
    max_div_err = 0.0
    max_psi_err = 0.0
    max_orth_err = 0.0

    for x, y, t in test_points:
        u, v = u_field(x, y, t)
        du_dx = (u_field(x + eps_x, y, t)[0] - u_field(x - eps_x, y, t)[0]) / (2.0 * eps_x)
        dv_dy = (u_field(x, y + eps_x, t)[1] - u_field(x, y - eps_x, t)[1]) / (2.0 * eps_x)
        max_div_err = max(max_div_err, abs(du_dx + dv_dy))

        dpsi_dx = (psi(x + eps_x, y, t) - psi(x - eps_x, y, t)) / (2.0 * eps_x)
        dpsi_dy = (psi(x, y + eps_x, t) - psi(x, y - eps_x, t)) / (2.0 * eps_x)
        max_psi_err = max(max_psi_err, abs(dpsi_dy - u), abs(-dpsi_dx - v))
        max_orth_err = max(max_orth_err, abs(u * dpsi_dx + v * dpsi_dy))

    assert max_div_err < 1e-9, f"Incompressibility failed: {max_div_err}"
    assert max_psi_err < 1e-9, f"Streamfunction check failed: {max_psi_err}"
    assert max_orth_err < 1e-9, f"u . grad(psi) != 0: {max_orth_err}"

    # 2. Check streamlines (x + 1) * y = C at t = pi/2
    t_half_pi = math.pi / 2.0
    for C in [-3.5, -0.5, 0.0, 1.2, 4.0]:
        for x in [-2.5, -1.3, 0.4, 2.7]:
            y = C / (x + 1.0)
            assert abs(psi(x, y, t_half_pi) - C) < 1e-12
            # Tangent vector to (x + 1) y = C is (x + 1, -y) which must be parallel to u(x, y, pi/2)
            u, v = u_field(x, y, t_half_pi)
            tx, ty = (x + 1.0, -y)
            cross = u * ty - v * tx
            assert abs(cross) < 1e-12

    # 3. Check exact pathline against ODEs, ICs, eliminated Cartesian form, and RK4 integration
    max_ode_err = 0.0
    max_rk4_err = 0.0
    max_cart_err = 0.0

    for x0 in [-2.0, -0.5, 0.0, 1.3]:
        x_init, y_init = path_exact(0.0, x0)
        assert abs(x_init - x0) < 1e-14 and abs(y_init - 1.0) < 1e-14

        for t in [0.25, 1.0, 2.5, 4.0]:
            x, y = path_exact(t, x0)
            # Finite-difference time derivatives
            xp, yp = path_exact(t + eps_t, x0)
            xm, ym = path_exact(t - eps_t, x0)
            dxdt = (xp - xm) / (2.0 * eps_t)
            dydt = (yp - ym) / (2.0 * eps_t)
            u, v = u_field(x, y, t)
            max_ode_err = max(max_ode_err, abs(dxdt - u), abs(dydt - v))

            # Eliminated Cartesian form: x = (x0 + 1/2)/y - 1/2 * (cos(ln y) - sin(ln y))
            x_cart = (x0 + 0.5) / y - 0.5 * (math.cos(math.log(y)) - math.sin(math.log(y)))
            max_cart_err = max(max_cart_err, abs(x_cart - x))

        # RK4 check at t = 3.0
        x_num, y_num = rk4_integrate(x0, 1.0, 3.0, steps=15000)
        x_ex, y_ex = path_exact(3.0, x0)
        max_rk4_err = max(max_rk4_err, abs(x_num - x_ex), abs(y_num - y_ex))

    assert max_ode_err < 1e-7, f"ODE check failed: {max_ode_err}"
    assert max_cart_err < 1e-12, f"Cartesian path check failed: {max_cart_err}"
    assert max_rk4_err < 1e-9, f"RK4 check failed: {max_rk4_err}"

    # 4. Check boundedness for x0 = -1/2 vs divergence for perturbed x0
    max_abs_x_crit = 0.0
    for k in range(1001):
        t = 0.05 * k  # up to t = 50
        x, y = path_exact(t, -0.5)
        max_abs_x_crit = max(max_abs_x_crit, abs(x))
        assert abs(x) <= 1.0 / math.sqrt(2.0) + 1e-12
        assert 0.0 < y <= 1.0 + 1e-15

    x_plus, _ = path_exact(30.0, -0.5 + 1e-4)
    x_minus, _ = path_exact(30.0, -0.5 - 1e-4)
    assert x_plus > 1e8 and x_minus < -1e8

    print("IB/2005/P1/q5E verification PASSED:")
    print(f"  max incompressibility error  = {max_div_err:.3e}")
    print(f"  max streamfunction PDE error = {max_psi_err:.3e}")
    print(f"  max u.grad(psi) error        = {max_orth_err:.3e}")
    print(f"  max pathline ODE error       = {max_ode_err:.3e}")
    print(f"  max Cartesian path error     = {max_cart_err:.3e}")
    print(f"  max RK4 comparison error     = {max_rk4_err:.3e}")
    print(f"  critical x0 = -1/2: max |x(t)| on [0, 50] = {max_abs_x_crit:.12f} (bound 1/sqrt(2) = {1/math.sqrt(2):.12f})")
    print(f"  perturbed x0 = -0.5 +/- 1e-4 at t=30: x = {x_plus:.3e}, {x_minus:.3e}")


if __name__ == "__main__":
    main()
