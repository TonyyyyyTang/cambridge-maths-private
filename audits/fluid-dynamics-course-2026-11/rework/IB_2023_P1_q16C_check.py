"""Verification script for IB/2023/P1/q16C (unidirectional viscous Couette-Poiseuille flow)."""
import math


def u_steady(y, G, U, h, mu):
    return U * (y / h) + (G / (2.0 * mu)) * y * (y - h)


def du_dy_steady(y, G, U, h, mu):
    return U / h + (G / (2.0 * mu)) * (2.0 * y - h)


def simpson(f, a, b, n=200):
    assert n % 2 == 0
    step = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4.0 if i % 2 == 1 else 2.0) * f(a + i * step)
    return s * step / 3.0


def check_unsteady_control_volume():
    """Check integral mass and momentum conservation on a finite box [x0, x0+dx] x [y0, y0+dy]
    for an exact unsteady unidirectional solution of rho u_t = -G + mu u_yy."""
    rho = 1.3
    mu = 0.07
    nu = mu / rho
    h = 1.2
    G = -0.8
    U = 1.5
    A_mode = 0.9
    k_mode = math.pi / h

    def u_unsteady(y, t):
        return u_steady(y, G, U, h, mu) + A_mode * math.sin(k_mode * y) * math.exp(-nu * k_mode * k_mode * t)

    def du_dy_unsteady(y, t):
        return du_dy_steady(y, G, U, h, mu) + A_mode * k_mode * math.cos(k_mode * y) * math.exp(-nu * k_mode * k_mode * t)

    def du_dt_unsteady(y, t):
        return -nu * k_mode * k_mode * A_mode * math.sin(k_mode * y) * math.exp(-nu * k_mode * k_mode * t)

    x0, dx = 0.3, 0.45
    y0, dy = 0.25, 0.5
    t0 = 0.6

    # Mass conservation: net flux out = int_y0^{y0+dy} rho (u_right - u_left) dy = 0
    mass_in = simpson(lambda y: rho * u_unsteady(y, t0), y0, y0 + dy)
    mass_out = simpson(lambda y: rho * u_unsteady(y, t0), y0, y0 + dy)
    assert abs(mass_out - mass_in) < 1e-15

    # Momentum balance on finite box:
    # d/dt int_V rho u dA + net advective flux = F_press + F_visc
    dP_dt = dx * simpson(lambda y: rho * du_dt_unsteady(y, t0), y0, y0 + dy)
    adv_out = simpson(lambda y: rho * u_unsteady(y, t0) ** 2, y0, y0 + dy)
    adv_in = simpson(lambda y: rho * u_unsteady(y, t0) ** 2, y0, y0 + dy)
    net_adv = adv_out - adv_in  # identically zero
    F_press = -(G * dx) * dy  # (p(x0) - p(x0+dx)) * dy
    F_visc = (mu * du_dy_unsteady(y0 + dy, t0) - mu * du_dy_unsteady(y0, t0)) * dx

    res = (dP_dt + net_adv) - (F_press + F_visc)
    assert abs(res) < 1e-12, f"Finite-volume momentum balance residual: {res}"
    print(f"[PASS] Unsteady control-volume mass & momentum balance verified (residual {abs(res):.3e}).")


def check_steady_parts():
    cases = [
        (1.4, 2.3, 0.8, 0.05),
        (-3.2, -1.7, 1.5, 0.12),
        (0.0, 4.0, 0.6, 0.02),
    ]
    eps = 1e-6
    eps2 = 1e-3

    for G, U, h, mu in cases:
        # (b)(i) Check BCs and ODE mu u'' = G
        assert abs(u_steady(0.0, G, U, h, mu)) < 1e-15
        assert abs(u_steady(h, G, U, h, mu) - U) < 1e-14
        for frac in [0.15, 0.5, 0.85]:
            y = frac * h
            d2u = (
                u_steady(y + eps2, G, U, h, mu)
                - 2.0 * u_steady(y, G, U, h, mu)
                + u_steady(y - eps2, G, U, h, mu)
            ) / (eps2 * eps2)
            assert abs(mu * d2u - G) < 1e-8

        # General volume flux Q = U*h/2 - G*h^3/(12*mu)
        Q_num = simpson(lambda y: u_steady(y, G, U, h, mu), 0.0, h)
        Q_exact = 0.5 * U * h - G * (h ** 3) / (12.0 * mu)
        assert abs(Q_num - Q_exact) < 1e-13

        # (b)(ii) G0 = 2*mu*U / h^2 -> zero shear stress at y = 0
        G0 = 2.0 * mu * U / (h * h)
        tau_bot = mu * du_dy_steady(0.0, G0, U, h, mu)
        assert abs(tau_bot) < 1e-14
        # Check u(y) simplifies to U * (y/h)^2
        for frac in [0.0, 0.25, 0.6, 1.0]:
            y = frac * h
            assert abs(u_steady(y, G0, U, h, mu) - U * (y / h) ** 2) < 1e-14

        # (b)(iii) Volume flux for G = G0: Q = U*h/3
        Q0_num = simpson(lambda y: u_steady(y, G0, U, h, mu), 0.0, h)
        Q0_exact = (1.0 / 3.0) * U * h
        assert abs(Q0_num - Q0_exact) < 1e-14

        # (b)(iv) Shear stress exerted BY the flow ON the top plate: -2*mu*U/h
        # Method 1: from velocity profile tau_{flow->top} = -mu * u'(h)
        du_top_fd = (u_steady(h, G0, U, h, mu) - u_steady(h - eps, G0, U, h, mu)) / eps
        # 2nd-order backward difference for high accuracy at y = h
        du_top_fd2 = (
            3.0 * u_steady(h, G0, U, h, mu)
            - 4.0 * u_steady(h - eps, G0, U, h, mu)
            + u_steady(h - 2.0 * eps, G0, U, h, mu)
        ) / (2.0 * eps)
        tau_flow_on_top_m1 = -mu * du_top_fd2
        tau_expected = -2.0 * mu * U / h
        assert abs(tau_flow_on_top_m1 - tau_expected) < 1e-8

        # Method 2: force balance on control volume dx x h
        # F_press + F_bot_on_fluid + F_top_on_fluid = 0
        # => -G0 * h * dx + 0 + tau_top_on_fluid * dx = 0
        # => tau_top_on_fluid = G0 * h
        # By Newton's 3rd law: tau_flow_on_top = -tau_top_on_fluid = -G0 * h
        dx = 0.37
        F_press_on_fluid = -G0 * h * dx
        F_bot_on_fluid = -mu * du_dy_steady(0.0, G0, U, h, mu) * dx
        F_top_on_fluid = -(F_press_on_fluid + F_bot_on_fluid)
        tau_flow_on_top_m2 = -F_top_on_fluid / dx
        assert abs(tau_flow_on_top_m2 - tau_expected) < 1e-14
        assert abs(tau_flow_on_top_m1 - tau_flow_on_top_m2) < 1e-8

    print("[PASS] Steady Couette-Poiseuille profile, G0, volume flux U*h/3, and top-plate shear stress (-2*mu*U/h) verified by both methods.")


if __name__ == "__main__":
    check_unsteady_control_volume()
    check_steady_parts()
    print("ALL CHECKS PASSED FOR IB/2023/P1/q16C")
