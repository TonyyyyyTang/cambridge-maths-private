#!/usr/bin/env python3
"""Independent verification script for IB/2021/P2/q5A (clepsydra / constant-rate draining container).

Standard-library-only Python 3 verification of:
1. Leading-order Torricelli solution r(z) = r0*(2*g*z/c^2)^(1/4) and A(t) = (pi*r0^2/c)*sqrt(2*g*(hI - c*t)):
   - RK4 integration of dh/dt = -(A0/A(h))*sqrt(2*g*h) confirms dh/dt = -c = const.
   - Cross-sectional area A(t), dA/dt = -pi^2*r0^4*g/(c*A), and linear decay of A(t)^2.
   - Simpson quadrature verifies total volume V(hI) = (2/3)*AI*hI equals total outflow integral.
2. Exact steady-Bernoulli solution retaining (1/2)*c^2: r(z) = r0*(1 + 2*g*z/c^2)^(1/4):
   - RK4 integration of dh/dt = -A0*sqrt(2*g*h)/sqrt(A(h)^2 - A0^2) confirms dh/dt = -c = const.
   - Area A(t) = pi*r0^2*sqrt(1 + 2*g*(hI - c*t)/c^2) = sqrt(AI^2 - 2*pi^2*r0^4*g*t/c), r(0)=r0.
   - Total volume conservation via Simpson quadrature.
3. Asymptotic scaling check: both free-surface KE (1/2)*c^2 and unsteady Bernoulli acceleration
   int_0^h (dv/dt) dz are O((A0/A(h))^2 * g*h) = O((r0/r)^4 * g*h).
"""

import math


def simpson(func, a, b, n=2000):
    """Composite Simpson's rule on [a, b] with even n."""
    h = (b - a) / n
    s = func(a) + func(b)
    for i in range(1, n):
        x = a + i * h
        s += (4.0 if i % 2 == 1 else 2.0) * func(x)
    return s * h / 3.0


def check_torricelli_solution():
    """Verify leading-order Torricelli clepsydra solution."""
    g = 9.81
    cases = [
        (1.0, 0.01, 0.005),   # (hI, r0, c)
        (2.5, 0.02, 0.015),
        (0.8, 0.005, 0.002),
    ]
    for hI, r0, c in cases:
        A0 = math.pi * r0 * r0

        def r_of_z(z):
            return r0 * ((2.0 * g * z) / (c * c)) ** 0.25

        def A_of_z(z):
            return math.pi * r_of_z(z) ** 2

        AI = A_of_z(hI)
        rI = r_of_z(hI)
        T = hI / c

        # Verify equivalent form r(z) = rI * (z / hI)^(1/4) and c = (r0/rI)^2 * sqrt(2*g*hI)
        assert abs(c - (r0 / rI) ** 2 * math.sqrt(2.0 * g * hI)) < 1e-14
        for frac in [0.05, 0.25, 0.6, 0.95]:
            z = frac * hI
            assert abs(r_of_z(z) - rI * (z / hI) ** 0.25) < 1e-14

        # RK4 integration of dh/dt = -(A0 / A(h)) * sqrt(2*g*h) up to 0.99*T
        def dh_dt(h):
            return -(A0 / A_of_z(h)) * math.sqrt(2.0 * g * h)

        steps = 2000
        t_end = 0.99 * T
        dt = t_end / steps
        h = hI
        for step in range(1, steps + 1):
            k1 = dh_dt(h)
            k2 = dh_dt(h + 0.5 * dt * k1)
            k3 = dh_dt(h + 0.5 * dt * k2)
            k4 = dh_dt(h + dt * k3)
            h += (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
            t = step * dt
            assert abs(h - (hI - c * t)) < 1e-12

            # Verify A(t) formulas
            A_cur = A_of_z(h)
            A_form1 = (A0 / c) * math.sqrt(2.0 * g * (hI - c * t))
            A_form2 = AI * math.sqrt(1.0 - c * t / hI)
            A_form3 = math.sqrt(AI * AI - (2.0 * A0 * A0 * g / c) * t)
            assert abs(A_cur - A_form1) < 1e-12
            assert abs(A_cur - A_form2) < 1e-12
            assert abs(A_cur - A_form3) < 1e-12

        # Finite-difference check of dA/dt = -A0^2 * g / (c * A)
        dt_fd = 1e-7 * T
        for frac in [0.1, 0.5, 0.85]:
            t0 = frac * T
            A_p = (A0 / c) * math.sqrt(2.0 * g * (hI - c * (t0 + dt_fd)))
            A_m = (A0 / c) * math.sqrt(2.0 * g * (hI - c * (t0 - dt_fd)))
            A_0 = (A0 / c) * math.sqrt(2.0 * g * (hI - c * t0))
            dA_dt_num = (A_p - A_m) / (2.0 * dt_fd)
            dA_dt_exact = -(A0 * A0 * g) / (c * A_0)
            assert abs(dA_dt_num - dA_dt_exact) / abs(dA_dt_exact) < 1e-7

        # Volume conservation via quadrature: int_0^hI A(z) dz == int_0^T A0*sqrt(2*g*(hI - c*t)) dt == (2/3)*AI*hI
        # Use substitution z = u^2 to avoid sqrt'(0) singularity in Simpson's rule
        V_tank = simpson(lambda u: A_of_z(u * u) * 2.0 * u, 0.0, math.sqrt(hI), n=2000)
        V_out = simpson(
            lambda u: A0 * math.sqrt(2.0 * g) * u * (2.0 * u / c), 0.0, math.sqrt(hI), n=2000
        )
        V_exact = (2.0 / 3.0) * AI * hI
        assert abs(V_tank - V_exact) < 1e-13
        assert abs(V_out - V_exact) < 1e-13

    print("[PASS] Torricelli clepsydra: r(z) ~ z^(1/4), RK4 constant descent rate, A(t), dA/dt, and volume conservation")


def check_retained_surface_ke_solution():
    """Verify exact steady-Bernoulli solution retaining (1/2)*c^2."""
    g = 9.81
    hI, r0, c = 1.2, 0.02, 0.03
    A0 = math.pi * r0 * r0
    T = hI / c

    def r_exact(z):
        return r0 * (1.0 + 2.0 * g * z / (c * c)) ** 0.25

    def A_exact(z):
        return math.pi * r_exact(z) ** 2

    AI = A_exact(hI)
    assert abs(r_exact(0.0) - r0) < 1e-15
    assert abs(A_exact(0.0) - A0) < 1e-15
    assert abs(c - A0 * math.sqrt(2.0 * g * hI / (AI * AI - A0 * A0))) < 1e-14

    # RK4 integration of dh/dt = -A0 * sqrt(2*g*h) / sqrt(A(h)^2 - A0^2)
    def dh_dt(h):
        Ah = A_exact(h)
        return -A0 * math.sqrt(2.0 * g * h) / math.sqrt(Ah * Ah - A0 * A0)

    steps = 2000
    t_end = 0.99 * T
    dt = t_end / steps
    h = hI
    for step in range(1, steps + 1):
        k1 = dh_dt(h)
        k2 = dh_dt(h + 0.5 * dt * k1)
        k3 = dh_dt(h + 0.5 * dt * k2)
        k4 = dh_dt(h + dt * k3)
        h += (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        t = step * dt
        assert abs(h - (hI - c * t)) < 1e-12
        A_cur = A_exact(h)
        A_t = A0 * math.sqrt(1.0 + 2.0 * g * (hI - c * t) / (c * c))
        A_t2 = math.sqrt(AI * AI - (2.0 * A0 * A0 * g / c) * t)
        assert abs(A_cur - A_t) < 1e-12
        assert abs(A_cur - A_t2) < 1e-12

    # Volume conservation via composite Simpson on a graded mesh resolving z ~ c^2/(2g)
    nodes_z = [0.0, 1e-4, 1e-3, 1e-2, 1e-1, hI]
    V_tank = sum(simpson(A_exact, nodes_z[i], nodes_z[i + 1], n=1000) for i in range(len(nodes_z) - 1))
    nodes_t = [(hI - z) / c for z in reversed(nodes_z)]
    V_out = sum(
        simpson(lambda tau: A0 * math.sqrt(c * c + 2.0 * g * (hI - c * tau)), nodes_t[i], nodes_t[i + 1], n=1000)
        for i in range(len(nodes_t) - 1)
    )
    V_closed = (c * c * A0 / (3.0 * g)) * ((1.0 + 2.0 * g * hI / (c * c)) ** 1.5 - 1.0)
    assert abs(V_tank - V_closed) < 1e-12, f"V_tank={V_tank} vs V_closed={V_closed}"
    assert abs(V_out - V_closed) < 1e-12, f"V_out={V_out} vs V_closed={V_closed}"

    print("[PASS] Steady Bernoulli with (1/2)c^2 retained: r(z)=r0*(1+2gz/c^2)^(1/4), RK4, A(t), and volume conservation")


def check_asymptotic_consistency():
    """Verify (1/2)*c^2 and unsteady acceleration int_0^h (dv/dt) dz are both O((A0/A)^2 * g*h)."""
    g = 9.81
    hI = 1.5
    r0 = 0.01
    rI = 0.25  # small hole: r0/rI = 0.04, eps = A0/AI = 0.0016
    A0 = math.pi * r0 * r0
    AI = math.pi * rI * rI
    c = (A0 / AI) * math.sqrt(2.0 * g * hI)

    # Check relative difference between Torricelli and retained-(1/2)c^2 at z = hI/2
    z = 0.5 * hI
    r_torr = r0 * (2.0 * g * z / (c * c)) ** 0.25
    r_full = r0 * (1.0 + 2.0 * g * z / (c * c)) ** 0.25
    eps_z = (r0 / r_torr) ** 2
    rel_diff = (r_full - r_torr) / r_torr
    # Taylor expansion: (1 + eps_z^2)^(1/4) - 1 ~ (1/4)*eps_z^2
    assert abs(rel_diff - 0.25 * eps_z * eps_z) / (0.25 * eps_z * eps_z) < 1e-3

    # Check unsteady term int_0^h (dv/dt) dz directly via finite difference in t
    # on the regular profile A_full(z) = A0 * sqrt(1 + 2*g*z/c^2), where v(z, t) = A0*u0(t)/A_full(z)
    h = 0.6 * hI
    t0 = (hI - h) / c
    dt_fd = 1e-6

    def A_full(z_val):
        return A0 * math.sqrt(1.0 + 2.0 * g * z_val / (c * c))

    def dv_dt_at(z_val):
        u0_p = math.sqrt(c * c + 2.0 * g * (hI - c * (t0 + dt_fd)))
        u0_m = math.sqrt(c * c + 2.0 * g * (hI - c * (t0 - dt_fd)))
        return (A0 / A_full(z_val)) * (u0_p - u0_m) / (2.0 * dt_fd)

    nodes_z = [0.0, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, h]
    unsteady_int = sum(simpson(dv_dt_at, nodes_z[i], nodes_z[i + 1], n=400) for i in range(len(nodes_z) - 1))

    Ah = A_full(h)
    eps_h = A0 / Ah
    # Exact analytic value: (-g*c/u0) * A0 * 2*h / (Ah + A0) = -2*g*h * eps_h^2 / (1 + eps_h)
    unsteady_exact = -2.0 * g * h * eps_h * eps_h / (1.0 + eps_h)
    surface_ke = 0.5 * c * c
    # Since c^2 / (2*g*h) = eps_h^2 / (1 - eps_h^2):
    assert abs(unsteady_int - unsteady_exact) / abs(unsteady_exact) < 1e-7
    assert abs(surface_ke / (g * h) - eps_h * eps_h / (1.0 - eps_h * eps_h)) < 1e-12

    print(
        f"[PASS] Asymptotic scaling verified (eps={eps_h:.4e}): "
        f"(1/2)c^2/(gh)={surface_ke/(g*h):.3e} (~eps^2), "
        f"|unsteady|/(gh)={abs(unsteady_int)/(g*h):.3e} (~2*eps^2)"
    )


if __name__ == "__main__":
    check_torricelli_solution()
    check_retained_surface_ke_solution()
    check_asymptotic_consistency()
    print("ALL CHECKS PASSED FOR IB/2021/P2/q5A")
