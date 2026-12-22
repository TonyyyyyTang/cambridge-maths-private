#!/usr/bin/env python3
"""Independent verification script for IB/2025/P3/q16D (inviscid flow between hinged closing plates).

Standard-library-only Python 3 verification of:
1. Equivalence of polar and Cartesian forms of phi, psi, and u.
2. Polar and Cartesian Laplace's equation, div(u)=0, curl(u)=0, and streamfunction relations.
3. Kinematic boundary conditions on moving plates theta = +-alpha.
4. Streamline property u.grad(psi)=0 and RK4 streamline tracing confirming rectangular hyperbolae xy = const.
5. Flux Q across r = R, -alpha < theta < alpha via Simpson quadrature, streamfunction difference,
   and closed-sector divergence-theorem mass balance.
6. Side-remark verification of the singular case alpha = pi/2 logarithmic harmonic potential.
"""

import math


def phi_polar(r, th, alpha, omega):
    return (omega * r * r * math.cos(2.0 * th)) / (2.0 * math.sin(2.0 * alpha))


def psi_polar(r, th, alpha, omega):
    return (omega * r * r * math.sin(2.0 * th)) / (2.0 * math.sin(2.0 * alpha))


def vel_polar(r, th, alpha, omega):
    s = math.sin(2.0 * alpha)
    ur = omega * r * math.cos(2.0 * th) / s
    uth = -omega * r * math.sin(2.0 * th) / s
    return ur, uth


def phi_cart(x, y, alpha, omega):
    return omega * (x * x - y * y) / (2.0 * math.sin(2.0 * alpha))


def psi_cart(x, y, alpha, omega):
    return omega * x * y / math.sin(2.0 * alpha)


def vel_cart(x, y, alpha, omega):
    k = omega / math.sin(2.0 * alpha)
    return k * x, -k * y


def check_pde_and_equivalence():
    """Verify polar/Cartesian equivalence, Laplace, div=0, curl=0, and streamfunction relations."""
    cases = [
        (0.3, 1.5),          # 0 < alpha < pi/4
        (math.pi / 4, 2.0),  # alpha = pi/4
        (1.1, 0.8),          # pi/4 < alpha < pi/2
        (2.1, 1.3),          # pi/2 < alpha < pi
    ]
    h = 1e-6
    h2 = 1e-4

    for alpha, omega in cases:
        for r in [0.4, 1.7, 3.2]:
            for frac in [-0.8, -0.25, 0.0, 0.35, 0.9]:
                th = frac * alpha
                x = r * math.cos(th)
                y = r * math.sin(th)

                # Equivalence of polar and Cartesian potentials
                assert abs(phi_polar(r, th, alpha, omega) - phi_cart(x, y, alpha, omega)) < 1e-13
                assert abs(psi_polar(r, th, alpha, omega) - psi_cart(x, y, alpha, omega)) < 1e-13

                # Velocity conversion between polar and Cartesian
                ur, uth = vel_polar(r, th, alpha, omega)
                ux, uy = vel_cart(x, y, alpha, omega)
                ur_from_cart = ux * math.cos(th) + uy * math.sin(th)
                uth_from_cart = -ux * math.sin(th) + uy * math.cos(th)
                assert abs(ur - ur_from_cart) < 1e-13
                assert abs(uth - uth_from_cart) < 1e-13

                # Polar gradient of phi and curl of psi
                dphi_dr = (phi_polar(r + h, th, alpha, omega) - phi_polar(r - h, th, alpha, omega)) / (2 * h)
                dphi_dth = (phi_polar(r, th + h, alpha, omega) - phi_polar(r, th - h, alpha, omega)) / (2 * h)
                dpsi_dr = (psi_polar(r + h, th, alpha, omega) - psi_polar(r - h, th, alpha, omega)) / (2 * h)
                dpsi_dth = (psi_polar(r, th + h, alpha, omega) - psi_polar(r, th - h, alpha, omega)) / (2 * h)

                assert abs(dphi_dr - ur) < 1e-8
                assert abs(dphi_dth / r - uth) < 1e-8
                assert abs(dpsi_dth / r - ur) < 1e-8
                assert abs(-dpsi_dr - uth) < 1e-8

                # Polar Laplace's equation: (1/r)*d/dr(r*phi_r) + (1/r^2)*phi_thth = 0
                r_phir_p = (r + h2 / 2) * (
                    phi_polar(r + h2, th, alpha, omega) - phi_polar(r, th, alpha, omega)
                ) / h2
                r_phir_m = (r - h2 / 2) * (
                    phi_polar(r, th, alpha, omega) - phi_polar(r - h2, th, alpha, omega)
                ) / h2
                rad_term = (r_phir_p - r_phir_m) / (r * h2)
                ang_term = (
                    phi_polar(r, th + h2, alpha, omega)
                    - 2.0 * phi_polar(r, th, alpha, omega)
                    + phi_polar(r, th - h2, alpha, omega)
                ) / (r * r * h2 * h2)
                assert abs(rad_term + ang_term) < 1e-6, f"Polar Laplace residual: {rad_term + ang_term}"

                # Polar div(u) = (1/r)*d(r*ur)/dr + (1/r)*d(uth)/dth = 0
                d_rur_dr = (
                    (r + h) * vel_polar(r + h, th, alpha, omega)[0]
                    - (r - h) * vel_polar(r - h, th, alpha, omega)[0]
                ) / (2 * h)
                d_uth_dth = (
                    vel_polar(r, th + h, alpha, omega)[1] - vel_polar(r, th - h, alpha, omega)[1]
                ) / (2 * h)
                div_u = (d_rur_dr + d_uth_dth) / r
                assert abs(div_u) < 1e-8

                # Polar vorticity omega_z = (1/r)*d(r*uth)/dr - (1/r)*d(ur)/dth = 0
                d_ruth_dr = (
                    (r + h) * vel_polar(r + h, th, alpha, omega)[1]
                    - (r - h) * vel_polar(r - h, th, alpha, omega)[1]
                ) / (2 * h)
                d_ur_dth = (
                    vel_polar(r, th + h, alpha, omega)[0] - vel_polar(r, th - h, alpha, omega)[0]
                ) / (2 * h)
                curl_u = (d_ruth_dr - d_ur_dth) / r
                assert abs(curl_u) < 1e-8

                # Orthogonality of streamlines and velocity: u . grad(psi) = 0
                assert abs(ur * dpsi_dr + uth * (dpsi_dth / r)) < 1e-8

    print("[PASS] Polar/Cartesian equivalence, Laplace=0, div(u)=0, curl(u)=0, u.grad(psi)=0")


def check_boundary_conditions():
    """Verify kinematic boundary conditions on the moving plates theta = +-alpha."""
    for alpha, omega in [(0.3, 1.5), (math.pi / 4, 2.0), (1.1, 0.8), (2.1, 1.3)]:
        for r in [0.1, 1.0, 2.7, 5.0]:
            _, uth_plus = vel_polar(r, alpha, alpha, omega)
            _, uth_minus = vel_polar(r, -alpha, alpha, omega)
            assert abs(uth_plus - (-omega * r)) < 1e-14
            assert abs(uth_minus - (omega * r)) < 1e-14
        # Regularity at hinge r = 0
        ur0, uth0 = vel_polar(0.0, 0.2 * alpha, alpha, omega)
        assert abs(ur0) < 1e-15 and abs(uth0) < 1e-15

    print("[PASS] Kinematic BCs u_theta(r, +-alpha) = -+Omega*r and hinge regularity u(0)=0")


def check_streamlines_rk4():
    """Trace instantaneous streamlines via RK4 and verify xy = const (rectangular hyperbolae)."""
    alpha, omega = 1.1, 1.4  # pi/4 < alpha < pi/2 to also check inward-then-outward turning
    r0 = 2.0
    x, y = r0 * math.cos(alpha), r0 * math.sin(alpha)
    xy0 = x * y
    psi0 = psi_cart(x, y, alpha, omega)

    dt = 0.002
    r_values = [math.hypot(x, y)]
    for _ in range(400):
        k1x, k1y = vel_cart(x, y, alpha, omega)
        k2x, k2y = vel_cart(x + 0.5 * dt * k1x, y + 0.5 * dt * k1y, alpha, omega)
        k3x, k3y = vel_cart(x + 0.5 * dt * k2x, y + 0.5 * dt * k2y, alpha, omega)
        k4x, k4y = vel_cart(x + dt * k3x, y + dt * k3y, alpha, omega)
        x += (dt / 6.0) * (k1x + 2 * k2x + 2 * k3x + k4x)
        y += (dt / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y)
        assert abs(x * y - xy0) < 1e-11
        assert abs(psi_cart(x, y, alpha, omega) - psi0) < 1e-11
        r_values.append(math.hypot(x, y))

    # For alpha > pi/4, verify minimum radius equals sqrt(2 * x0 * y0) at theta = pi/4
    r_min_pred = math.sqrt(2.0 * xy0)
    assert abs(min(r_values) - r_min_pred) < 1e-5

    print(f"[PASS] RK4 streamline tracing preserves xy={xy0:.6f}; min radius={min(r_values):.6f} (exact {r_min_pred:.6f})")


def check_flux():
    """Verify outward flux Q = Omega*R^2 by Simpson quadrature, streamfunction, and mass balance."""
    N = 4000  # even for Simpson's rule
    for alpha, omega, R in [
        (0.25, 1.3, 2.0),
        (math.pi / 4, 2.5, 1.7),
        (1.2, 0.9, 3.1),
        (2.3, 1.6, 1.4),
    ]:
        expected = omega * R * R

        # 1. Simpson's rule for int_{-alpha}^{alpha} u_r(R, th) * R dth
        dth = (2.0 * alpha) / N
        s = 0.0
        for i in range(N + 1):
            th = -alpha + i * dth
            ur, _ = vel_polar(R, th, alpha, omega)
            w = 1.0 if (i == 0 or i == N) else (4.0 if i % 2 == 1 else 2.0)
            s += w * ur * R
        Q_num = s * dth / 3.0
        assert abs(Q_num - expected) < 1e-12, f"Flux mismatch: {Q_num} vs {expected}"

        # 2. Streamfunction difference psi(R, alpha) - psi(R, -alpha)
        Q_psi = psi_polar(R, alpha, alpha, omega) - psi_polar(R, -alpha, alpha, omega)
        assert abs(Q_psi - expected) < 1e-13

        # 3. Closed-sector mass balance: Q + int_0^R u_th(r, +alpha) dr - int_0^R u_th(r, -alpha) dr = 0
        # Outward normal on theta=+alpha is +e_theta; on theta=-alpha is -e_theta.
        dr = R / N
        flux_plates = 0.0
        for i in range(N + 1):
            r = i * dr
            _, uth_p = vel_polar(r, alpha, alpha, omega)
            _, uth_m = vel_polar(r, -alpha, alpha, omega)
            w = 1.0 if (i == 0 or i == N) else (4.0 if i % 2 == 1 else 2.0)
            flux_plates += w * (uth_p - uth_m)
        flux_plates *= dr / 3.0
        assert abs(Q_num + flux_plates) < 1e-12

    print("[PASS] Outward flux Q = Omega*R^2 verified via Simpson quadrature, psi difference, and sector mass balance")


def check_singular_pi_over_2_remark():
    """Verify the side remark for alpha = pi/2: phi = -(Omega/pi)*r^2*(ln(r)*cos(2*th) - th*sin(2*th))."""
    omega = 1.7
    h = 1e-6
    h2 = 1e-4

    def phi_sing(r, th):
        return -(omega / math.pi) * r * r * (math.log(r) * math.cos(2.0 * th) - th * math.sin(2.0 * th))

    # Check polar Laplace's equation
    for r, th in [(1.2, 0.4), (2.5, -0.9), (0.7, 1.2)]:
        r_phir_p = (r + h2 / 2) * (phi_sing(r + h2, th) - phi_sing(r, th)) / h2
        r_phir_m = (r - h2 / 2) * (phi_sing(r, th) - phi_sing(r - h2, th)) / h2
        lap = (r_phir_p - r_phir_m) / (r * h2) + (
            phi_sing(r, th + h2) - 2.0 * phi_sing(r, th) + phi_sing(r, th - h2)
        ) / (r * r * h2 * h2)
        assert abs(lap) < 1e-5, f"Singular alpha=pi/2 Laplace residual: {lap}"

    # Check BCs at theta = +-pi/2
    for r in [0.5, 1.8, 3.0]:
        uth_p = (phi_sing(r, math.pi / 2 + h) - phi_sing(r, math.pi / 2 - h)) / (2 * h * r)
        uth_m = (phi_sing(r, -math.pi / 2 + h) - phi_sing(r, -math.pi / 2 - h)) / (2 * h * r)
        assert abs(uth_p - (-omega * r)) < 1e-7
        assert abs(uth_m - (omega * r)) < 1e-7

    # Check outward flux across r = R, -pi/2 < th < pi/2 equals Omega*R^2
    R = 2.3
    N = 1000
    dth = math.pi / N
    s = 0.0
    for i in range(N + 1):
        th = -math.pi / 2 + i * dth
        ur = (phi_sing(R + h, th) - phi_sing(R - h, th)) / (2 * h)
        w = 1.0 if (i == 0 or i == N) else (4.0 if i % 2 == 1 else 2.0)
        s += w * ur * R
    Q_sing = s * dth / 3.0
    assert abs(Q_sing - omega * R * R) < 1e-7

    print(f"[PASS] Singular case alpha=pi/2 remark verified: Laplace=0, BCs hold, Q={Q_sing:.8f} == {omega*R*R:.8f}")


if __name__ == "__main__":
    check_pde_and_equivalence()
    check_boundary_conditions()
    check_streamlines_rk4()
    check_flux()
    check_singular_pi_over_2_remark()
    print("ALL CHECKS PASSED FOR IB/2025/P3/q16D")
