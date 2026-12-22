#!/usr/bin/env python3
"""
Independent stdlib-only verification for IB/2008/P1/q17B (Kelvin-Helmholtz instability).
Checks:
1. Laplace's equation (incompressibility) for perturbation velocity potentials via 3D finite differences.
2. Linearised kinematic and dynamic boundary conditions at z = 0 via finite differences.
3. Determinant of the 3x3 homogeneous system for (A1, A2, zeta0) vanishes at both dispersion roots s_pm.
4. Full nonlinear kinematic & dynamic (unsteady Bernoulli) BCs on z = zeta(x,y,t) have O(zeta0^2) residual.
5. Explicit confirmation of the notation quirk: total potential in printed (ii) leaves O(1) mismatch rho1*U1^2 - rho2*U2^2.
6. Instability criterion across all regimes (Kelvin-Helmholtz, Rayleigh-Taylor, vortex sheet, deep-water limit).
"""

import cmath
import math


def dispersion_roots(rho1, rho2, U1, U2, g, k, ell):
    q = math.hypot(k, ell)
    mean_adv = -1j * k * (rho1 * U1 + rho2 * U2) / (rho1 + rho2)
    disc = (
        (k * k * rho1 * rho2 * (U1 - U2) ** 2) / ((rho1 + rho2) ** 2)
        - (q * g * (rho1 - rho2)) / (rho1 + rho2)
    )
    root = cmath.sqrt(disc)
    return mean_adv + root, mean_adv - root, disc


def det_3x3(m):
    a, b, c = m[0]
    d, e, f = m[1]
    g, h, i = m[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def mode_amplitudes(rho1, rho2, U1, U2, g, k, ell, s, zeta0):
    q = math.hypot(k, ell)
    A1 = (s + 1j * k * U1) * zeta0 / q
    A2 = -(s + 1j * k * U2) * zeta0 / q
    return A1, A2


def test_system_and_pdes():
    test_cases = [
        # (rho1, rho2, U1, U2, g, k, ell)
        (1000.0, 1.2, 0.5, 12.0, 9.81, 2.0, 0.5),     # unstable KH
        (1000.0, 1.2, 0.5, 2.0, 9.81, 0.3, 0.4),      # stable KH
        (1.2, 1000.0, 1.0, 1.0, 9.81, 0.7, 1.1),      # Rayleigh-Taylor unstable
        (500.0, 500.0, -1.5, 2.5, 9.81, 1.3, 0.8),    # pure vortex sheet
        (1000.0, 800.0, 1.0, 3.5, 9.81, 1.5, 0.0),    # 2D two-layer shear
    ]

    for rho1, rho2, U1, U2, g, k, ell in test_cases:
        q = math.hypot(k, ell)
        s_plus, s_minus, disc = dispersion_roots(rho1, rho2, U1, U2, g, k, ell)

        for s in (s_plus, s_minus):
            # 1. Check 3x3 homogeneous system for [A1, A2, zeta0]
            # Kin1: q*A1 - (s + i*k*U1)*zeta0 = 0
            # Kin2: -q*A2 - (s + i*k*U2)*zeta0 = 0
            # Dyn:  rho1*(s + i*k*U1)*A1 - rho2*(s + i*k*U2)*A2 + g*(rho1 - rho2)*zeta0 = 0
            M = [
                [q, 0.0, -(s + 1j * k * U1)],
                [0.0, -q, -(s + 1j * k * U2)],
                [rho1 * (s + 1j * k * U1), -rho2 * (s + 1j * k * U2), g * (rho1 - rho2)],
            ]
            det = det_3x3(M)
            scale = max(abs(rho1 * s * s * q), abs(g * (rho1 + rho2) * q * q), 1.0)
            assert abs(det) < 1e-11 * scale, f"Non-zero determinant {det}"

            # 2. Check Laplace's equation and linearised BCs via finite differences (real parts)
            zeta0 = 0.01 + 0.005j
            A1, A2 = mode_amplitudes(rho1, rho2, U1, U2, g, k, ell, s, zeta0)

            def phi1_tilde(x, y, z, t):
                return (A1 * cmath.exp(q * z + 1j * (k * x + ell * y) + s * t)).real

            def phi2_tilde(x, y, z, t):
                return (A2 * cmath.exp(-q * z + 1j * (k * x + ell * y) + s * t)).real

            def zeta_fn(x, y, t):
                return (zeta0 * cmath.exp(1j * (k * x + ell * y) + s * t)).real

            h2 = 1e-4
            h = 1e-6
            x0, y0, t0 = 0.37, -0.51, 0.12

            # Laplace in lower domain (z < 0)
            z1 = -0.4
            lap1 = (
                (phi1_tilde(x0 + h2, y0, z1, t0) - 2 * phi1_tilde(x0, y0, z1, t0) + phi1_tilde(x0 - h2, y0, z1, t0))
                + (phi1_tilde(x0, y0 + h2, z1, t0) - 2 * phi1_tilde(x0, y0, z1, t0) + phi1_tilde(x0, y0 - h2, z1, t0))
                + (phi1_tilde(x0, y0, z1 + h2, t0) - 2 * phi1_tilde(x0, y0, z1, t0) + phi1_tilde(x0, y0, z1 - h2, t0))
            ) / (h2 * h2)
            ref1 = max(abs(A1) * q * q * math.exp(q * z1 + s.real * t0), 1e-12)
            assert abs(lap1) < 1e-6 * ref1, f"Laplace failed in fluid 1: {lap1} vs {ref1}"

            # Laplace in upper domain (z > 0)
            z2 = 0.4
            lap2 = (
                (phi2_tilde(x0 + h2, y0, z2, t0) - 2 * phi2_tilde(x0, y0, z2, t0) + phi2_tilde(x0 - h2, y0, z2, t0))
                + (phi2_tilde(x0, y0 + h2, z2, t0) - 2 * phi2_tilde(x0, y0, z2, t0) + phi2_tilde(x0, y0 - h2, z2, t0))
                + (phi2_tilde(x0, y0, z2 + h2, t0) - 2 * phi2_tilde(x0, y0, z2, t0) + phi2_tilde(x0, y0, z2 - h2, t0))
            ) / (h2 * h2)
            ref2 = max(abs(A2) * q * q * math.exp(-q * z2 + s.real * t0), 1e-12)
            assert abs(lap2) < 1e-6 * ref2, f"Laplace failed in fluid 2: {lap2} vs {ref2}"

            # Decay at infinity
            assert abs(phi1_tilde(x0, y0, -50.0 / q, t0)) < 1e-18 * abs(A1) * math.exp(s.real * t0)
            assert abs(phi2_tilde(x0, y0, 50.0 / q, t0)) < 1e-18 * abs(A2) * math.exp(s.real * t0)

            # Linearised kinematic BCs at z = 0
            dphi1_dz = (phi1_tilde(x0, y0, h, t0) - phi1_tilde(x0, y0, -h, t0)) / (2 * h)
            dphi2_dz = (phi2_tilde(x0, y0, h, t0) - phi2_tilde(x0, y0, -h, t0)) / (2 * h)
            dzeta_dt = (zeta_fn(x0, y0, t0 + h) - zeta_fn(x0, y0, t0 - h)) / (2 * h)
            dzeta_dx = (zeta_fn(x0 + h, y0, t0) - zeta_fn(x0 - h, y0, t0)) / (2 * h)

            kin1_res = dphi1_dz - (dzeta_dt + U1 * dzeta_dx)
            kin2_res = dphi2_dz - (dzeta_dt + U2 * dzeta_dx)
            kin_scale = max(abs(dphi1_dz), abs(dphi2_dz), 1.0)
            assert abs(kin1_res) < 1e-7 * kin_scale, f"Kin1 residual: {kin1_res}"
            assert abs(kin2_res) < 1e-7 * kin_scale, f"Kin2 residual: {kin2_res}"

            # Linearised dynamic BC at z = 0
            dphi1_dx = (phi1_tilde(x0 + h, y0, 0.0, t0) - phi1_tilde(x0 - h, y0, 0.0, t0)) / (2 * h)
            dphi1_dt = (phi1_tilde(x0, y0, 0.0, t0 + h) - phi1_tilde(x0, y0, 0.0, t0 - h)) / (2 * h)
            dphi2_dx = (phi2_tilde(x0 + h, y0, 0.0, t0) - phi2_tilde(x0 - h, y0, 0.0, t0)) / (2 * h)
            dphi2_dt = (phi2_tilde(x0, y0, 0.0, t0 + h) - phi2_tilde(x0, y0, 0.0, t0 - h)) / (2 * h)
            zval = zeta_fn(x0, y0, t0)

            lhs = rho1 * (U1 * dphi1_dx + dphi1_dt + g * zval)
            rhs = rho2 * (U2 * dphi2_dx + dphi2_dt + g * zval)
            dyn_scale = max(abs(lhs), abs(rhs), 1.0)
            assert abs(lhs - rhs) < 1e-7 * dyn_scale, f"Dyn residual: {lhs - rhs}"


def test_nonlinear_quadratic_convergence():
    """Verify full nonlinear kinematic and dynamic BCs on z = zeta have O(zeta0^2) residual."""
    rho1, rho2, U1, U2, g, k, ell = 1000.0, 800.0, 1.0, 4.0, 9.81, 1.7, 0.6
    q = math.hypot(k, ell)
    s, _, _ = dispersion_roots(rho1, rho2, U1, U2, g, k, ell)
    x0, y0, t0 = 0.41, -0.23, 0.05
    p0 = 101325.0

    def nonlinear_residuals(eps):
        A1, A2 = mode_amplitudes(rho1, rho2, U1, U2, g, k, ell, s, eps)

        # Analytic derivatives of real parts at z = zeta
        phase = cmath.exp(1j * (k * x0 + ell * y0) + s * t0)
        z = (eps * phase).real
        zt = (s * eps * phase).real
        zx = (1j * k * eps * phase).real
        zy = (1j * ell * eps * phase).real

        e1 = A1 * cmath.exp(q * z) * phase
        u1 = U1 + (1j * k * e1).real
        v1 = (1j * ell * e1).real
        w1 = (q * e1).real
        phi1_t = (s * e1).real

        e2 = A2 * cmath.exp(-q * z) * phase
        u2 = U2 + (1j * k * e2).real
        v2 = (1j * ell * e2).real
        w2 = (-q * e2).real
        phi2_t = (s * e2).real

        # Exact kinematic BCs: w_i = z_t + u_i*z_x + v_i*z_y on z = zeta
        r_kin1 = abs(w1 - (zt + u1 * zx + v1 * zy))
        r_kin2 = abs(w2 - (zt + u2 * zx + v2 * zy))

        # Exact unsteady Bernoulli: p_i = p0 + 0.5*rho_i*U_i^2 - rho_i*(phi_i,t + 0.5*|u_i|^2 + g*z)
        p1 = p0 + 0.5 * rho1 * U1 * U1 - rho1 * (phi1_t + 0.5 * (u1 * u1 + v1 * v1 + w1 * w1) + g * z)
        p2 = p0 + 0.5 * rho2 * U2 * U2 - rho2 * (phi2_t + 0.5 * (u2 * u2 + v2 * v2 + w2 * w2) + g * z)
        r_dyn = abs(p1 - p2)

        # Also check the O(1) mismatch if total Phi_i = U_i*x + phi_i_tilde is plugged into printed (ii)
        printed_ii_total_diff = rho1 * (U1 * u1 + phi1_t + g * z) - rho2 * (U2 * u2 + phi2_t + g * z)
        return r_kin1, r_kin2, r_dyn, printed_ii_total_diff

    r1 = nonlinear_residuals(1e-4)
    r2 = nonlinear_residuals(5e-5)

    for idx, name in enumerate(["kin1", "kin2", "dyn"]):
        ratio = r1[idx] / r2[idx]
        assert 3.98 < ratio < 4.02, f"Expected O(eps^2) ratio ~4 for {name}, got {ratio}"

    expected_o1_mismatch = rho1 * U1 * U1 - rho2 * U2 * U2
    assert abs(r2[3] - expected_o1_mismatch) < 1e-2 * abs(expected_o1_mismatch)


def test_instability_regimes_and_limits():
    g = 9.81

    # 1. Rayleigh-Taylor (rho2 > rho1): unstable for ALL (k, ell) != (0, 0), even k=0 or U1=U2
    for k, ell in [(0.0, 1.0), (1.0, 0.0), (0.01, 0.02), (5.0, 3.0)]:
        s_plus, s_minus, disc = dispersion_roots(500.0, 1000.0, 2.0, 2.0, g, k, ell)
        assert disc > 0 and s_plus.real > 0 and s_minus.real < 0

    # 2. Stably stratified, no shear (rho1 > rho2, U1 = U2): neutrally stable for all modes
    for k, ell in [(0.0, 1.0), (1.0, 0.0), (2.5, 4.1)]:
        s_plus, s_minus, disc = dispersion_roots(1000.0, 500.0, 3.0, 3.0, g, k, ell)
        assert disc < 0 and abs(s_plus.real) < 1e-14 and abs(s_minus.real) < 1e-14

    # 3. Stably stratified with shear (rho1 > rho2, U1 != U2): exact threshold k^2 / q = g(rho1^2 - rho2^2) / (rho1*rho2*(U1-U2)^2)
    rho1, rho2, U1, U2 = 1000.0, 800.0, 1.0, 3.0
    k_crit = g * (rho1 * rho1 - rho2 * rho2) / (rho1 * rho2 * (U1 - U2) ** 2)
    # Test oblique wavevector at angle theta = 0.4
    theta = 0.4
    q_crit = k_crit / (math.cos(theta) ** 2)
    for factor, expect_unstable in [(0.99, False), (1.01, True)]:
        q = factor * q_crit
        k = q * math.cos(theta)
        ell = q * math.sin(theta)
        s_plus, _, disc = dispersion_roots(rho1, rho2, U1, U2, g, k, ell)
        if expect_unstable:
            assert disc > 0 and s_plus.real > 0
        else:
            assert disc < 0 and abs(s_plus.real) < 1e-14

    # 4. Deep-water free-surface limit (rho2 -> 0): s -> -i*k*U1 +/- i*sqrt(g*q)
    k, ell, U1 = 1.7, 0.9, 2.3
    q = math.hypot(k, ell)
    s_plus, s_minus, _ = dispersion_roots(1000.0, 1e-12, U1, 10.0, g, k, ell)
    expected_p = -1j * k * U1 + 1j * math.sqrt(g * q)
    expected_m = -1j * k * U1 - 1j * math.sqrt(g * q)
    assert abs(s_plus - expected_p) < 1e-8 and abs(s_minus - expected_m) < 1e-8

    # 5. Pure vortex sheet (rho1 = rho2, U1 != U2): s = -i*k*(U1+U2)/2 +/- |k*(U1-U2)|/2
    s_plus, s_minus, _ = dispersion_roots(750.0, 750.0, 1.0, 5.0, g, 2.0, 3.0)
    assert abs(s_plus - (-6j + 4.0)) < 1e-12
    assert abs(s_minus - (-6j - 4.0)) < 1e-12


if __name__ == "__main__":
    test_system_and_pdes()
    test_nonlinear_quadratic_convergence()
    test_instability_regimes_and_limits()
    print("ALL CHECKS PASSED for IB/2008/P1/q17B (Kelvin-Helmholtz instability).")
