#!/usr/bin/env python3
"""Independent verification script for IB/2007/P2/q8D (Fluid Dynamics).

Checks:
1. Laplace's equation nabla^2 phi = 0 via central finite differences.
2. Linearised kinematic and dynamic boundary conditions at y = 0 for both
   dispersion branches omega_pm = k*U +/- sqrt(g*k) and complex amplitude b.
3. Combined free-surface condition (d_t + U d_x)^2 phi_tilde + g d_y phi_tilde = 0.
4. Exact nonlinear KBC and DBC residuals on y = eta(x, t) scale as O(eps^2) as
   wave amplitude eps -> 0 (confirming F(t) = p0/rho + U^2/2 and linearisation).
5. Phase speeds c_pm = omega_pm/k and group speeds c_g,pm = d(omega_pm)/dk,
   Galilean invariance, stationary crest/group wavenumbers, and deep-water decay.
"""

import cmath
import math


def phi_tilde(x, y, t, k, omega, b):
    return (b * math.exp(k * y) * cmath.exp(1j * (k * x - omega * t))).real


def phi_full(x, y, t, U, k, omega, b):
    return U * x + phi_tilde(x, y, t, k, omega, b)


def eta_func(x, t, U, g, k, omega, b):
    # Complex amplitude a = i*(omega - k*U)*b / g = i*k*b / (omega - k*U)
    a1 = 1j * (omega - k * U) * b / g
    a2 = 1j * k * b / (omega - k * U)
    assert abs(a1 - a2) < 1e-13 * max(1.0, abs(a1)), f"Amplitude mismatch: {a1} vs {a2}"
    return (a1 * cmath.exp(1j * (k * x - omega * t))).real


def test_pde_and_linearised_bcs():
    g = 9.81
    U = 2.3
    k = 1.7
    b = 0.015 * cmath.exp(1j * 0.73)
    h = 1e-5
    h2 = 1e-3

    for sign in (+1, -1):
        omega = k * U + sign * math.sqrt(g * k)
        # Check dispersion relation
        assert abs((omega - k * U) ** 2 - g * k) < 1e-12

        # 1. Laplace's equation at several points in y < 0 (4th-order 5-point stencil)
        for x, y, t in [(0.3, -0.5, 0.2), (-1.1, -2.0, 1.4), (2.7, -0.05, -0.8)]:
            phi_xx = (
                -phi_full(x + 2 * h2, y, t, U, k, omega, b)
                + 16.0 * phi_full(x + h2, y, t, U, k, omega, b)
                - 30.0 * phi_full(x, y, t, U, k, omega, b)
                + 16.0 * phi_full(x - h2, y, t, U, k, omega, b)
                - phi_full(x - 2 * h2, y, t, U, k, omega, b)
            ) / (12.0 * h2 * h2)
            phi_yy = (
                -phi_full(x, y + 2 * h2, t, U, k, omega, b)
                + 16.0 * phi_full(x, y + h2, t, U, k, omega, b)
                - 30.0 * phi_full(x, y, t, U, k, omega, b)
                + 16.0 * phi_full(x, y - h2, t, U, k, omega, b)
                - phi_full(x, y - 2 * h2, t, U, k, omega, b)
            ) / (12.0 * h2 * h2)
            lap = phi_xx + phi_yy
            assert abs(lap) < 1e-8, f"Laplace residual too large: {lap}"

        # 2. Linearised KBC and DBC on y = 0
        for x, t in [(0.0, 0.0), (0.9, 0.4), (-1.7, 2.3), (3.1, -0.6)]:
            phi_y = (
                phi_full(x, h, t, U, k, omega, b)
                - phi_full(x, -h, t, U, k, omega, b)
            ) / (2.0 * h)
            eta_t = (
                eta_func(x, t + h, U, g, k, omega, b)
                - eta_func(x, t - h, U, g, k, omega, b)
            ) / (2.0 * h)
            eta_x = (
                eta_func(x + h, t, U, g, k, omega, b)
                - eta_func(x - h, t, U, g, k, omega, b)
            ) / (2.0 * h)
            kbc_res = phi_y - (eta_t + U * eta_x)
            assert abs(kbc_res) < 1e-8, f"Linearised KBC residual: {kbc_res}"

            pt_t = (
                phi_tilde(x, 0.0, t + h, k, omega, b)
                - phi_tilde(x, 0.0, t - h, k, omega, b)
            ) / (2.0 * h)
            pt_x = (
                phi_tilde(x + h, 0.0, t, k, omega, b)
                - phi_tilde(x - h, 0.0, t, k, omega, b)
            ) / (2.0 * h)
            eta_val = eta_func(x, t, U, g, k, omega, b)
            dbc_res = pt_t + U * pt_x + g * eta_val
            assert abs(dbc_res) < 1e-8, f"Linearised DBC residual: {dbc_res}"

            # Also check full-potential form: phi_t + U phi_x + g eta - U^2 = 0
            p_t = (
                phi_full(x, 0.0, t + h, U, k, omega, b)
                - phi_full(x, 0.0, t - h, U, k, omega, b)
            ) / (2.0 * h)
            p_x = (
                phi_full(x + h, 0.0, t, U, k, omega, b)
                - phi_full(x - h, 0.0, t, U, k, omega, b)
            ) / (2.0 * h)
            dbc_full_res = p_t + U * p_x + g * eta_val - U * U
            assert abs(dbc_full_res) < 1e-8, f"Full-phi DBC residual: {dbc_full_res}"

            # 3. Combined linearised BC: (d_t + U d_x)^2 phi_tilde + g d_y phi_tilde = 0
            # Analytic derivatives for exact second-order check:
            c_exp = b * cmath.exp(1j * (k * x - omega * t))
            conv2 = ((-1j * omega + 1j * k * U) ** 2 * c_exp).real
            gy_term = g * (k * c_exp).real
            assert abs(conv2 + gy_term) < 1e-13

        # 4. Real trigonometric equivalence check for general b = |b| e^{i alpha}
        b_abs = abs(b)
        alpha = cmath.phase(b)
        for x, t in [(0.4, 0.7), (-0.8, 1.9)]:
            theta = k * x - omega * t + alpha
            eta_trig = -sign * b_abs * math.sqrt(k / g) * math.sin(theta)
            eta_c = eta_func(x, t, U, g, k, omega, b)
            assert abs(eta_trig - eta_c) < 1e-14

    print("PASS: Laplace's equation, linearised KBC/DBC, combined BC, and trig form.")


def test_exact_nonlinear_scaling():
    """Verify exact nonlinear KBC and DBC on y = eta(x,t) have O(eps^2) residuals."""
    g = 9.81
    U = 2.0
    k = 1.5
    x, t = 0.65, 0.42
    unit_b = cmath.exp(1j * 0.4)

    for sign in (+1, -1):
        omega = k * U + sign * math.sqrt(g * k)
        ratios_kbc = []
        ratios_dbc = []
        eps_list = [1e-2, 1e-3, 1e-4]
        prev_kbc = None
        prev_dbc = None

        for eps in eps_list:
            b = eps * unit_b
            a = 1j * (omega - k * U) * b / g
            phase = cmath.exp(1j * (k * x - omega * t))

            eta = (a * phase).real
            eta_t = (-1j * omega * a * phase).real
            eta_x = (1j * k * a * phase).real

            # Exact derivatives of phi = U x + Re{b e^{k y} e^{i(kx - omega t)}} at y = eta
            e_ky = math.exp(k * eta)
            phi_x = U + (1j * k * b * e_ky * phase).real
            phi_y = (k * b * e_ky * phase).real
            phi_t = (-1j * omega * b * e_ky * phase).real

            # Exact KBC: phi_y - eta_t - phi_x * eta_x = 0 on y = eta
            kbc_exact = phi_y - eta_t - phi_x * eta_x
            # Exact DBC with F(t) = p0/rho + U^2/2:
            # phi_t + 0.5*(phi_x^2 + phi_y^2) + g*eta - 0.5*U^2 = 0 on y = eta
            dbc_exact = phi_t + 0.5 * (phi_x ** 2 + phi_y ** 2) + g * eta - 0.5 * U ** 2

            if prev_kbc is not None:
                # When eps decreases by factor 10, O(eps^2) residual decreases by ~100
                ratios_kbc.append(abs(prev_kbc / kbc_exact))
                ratios_dbc.append(abs(prev_dbc / dbc_exact))
            prev_kbc = kbc_exact
            prev_dbc = dbc_exact

        for r in ratios_kbc:
            assert 95.0 < r < 105.0, f"Expected O(eps^2) KBC ratio ~100, got {r}"
        for r in ratios_dbc:
            assert 95.0 < r < 105.0, f"Expected O(eps^2) DBC ratio ~100, got {r}"

    print("PASS: Exact nonlinear KBC & DBC residuals on y = eta scale cleanly as O(eps^2).")


def test_propagation_speeds_and_limits():
    g = 9.81
    U = 1.8
    dk = 1e-6

    for k in [0.4, 2.5, 10.0]:
        for sign in (+1, -1):
            omega = lambda kk: kk * U + sign * math.sqrt(g * kk)
            c_phase = omega(k) / k
            c_phase_expected = U + sign * math.sqrt(g / k)
            assert abs(c_phase - c_phase_expected) < 1e-14

            c_group_num = (omega(k + dk) - omega(k - dk)) / (2.0 * dk)
            c_group_expected = U + sign * 0.5 * math.sqrt(g / k)
            assert abs(c_group_num - c_group_expected) < 1e-9

    # Stationary wave crests for upstream mode: c_- = 0 at k = g / U^2
    k_stat_crest = g / (U ** 2)
    c_minus_crest = U - math.sqrt(g / k_stat_crest)
    cg_minus_crest = U - 0.5 * math.sqrt(g / k_stat_crest)
    assert abs(c_minus_crest) < 1e-14
    assert abs(cg_minus_crest - 0.5 * U) < 1e-14

    # Stationary wave group for upstream mode: c_{g,-} = 0 at k = g / (4 U^2)
    k_stat_group = g / (4.0 * U ** 2)
    cg_minus_group = U - 0.5 * math.sqrt(g / k_stat_group)
    c_minus_group = U - math.sqrt(g / k_stat_group)
    assert abs(cg_minus_group) < 1e-14
    assert abs(c_minus_group - (-U)) < 1e-14

    # Deep-water decay for k > 0
    k = 1.5
    b = 0.01
    omega = k * U + math.sqrt(g * k)
    assert abs(phi_tilde(0.0, -50.0, 0.0, k, omega, b)) < 1e-30

    print("PASS: Phase speeds, group speeds, stationary conditions, and deep-water decay.")


if __name__ == "__main__":
    test_pde_and_linearised_bcs()
    test_exact_nonlinear_scaling()
    test_propagation_speeds_and_limits()
    print("ALL CHECKS PASSED FOR IB/2007/P2/q8D.")
