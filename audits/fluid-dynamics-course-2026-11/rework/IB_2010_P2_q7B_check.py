#!/usr/bin/env python3
"""Independent verification script for IB/2010/P2/q7B (stdlib only)."""

import cmath
import math


def vortex_vel(x, y, x0, y0, kappa):
    """Velocity at (x, y) induced by a line vortex of circulation kappa at (x0, y0)."""
    dx = x - x0
    dy = y - y0
    r2 = dx * dx + dy * dy
    factor = kappa / (2.0 * math.pi * r2)
    return (-factor * dy, factor * dx)


def n_vortex_rhs(positions, kappa):
    """Induced velocities for N identical vortices of strength kappa."""
    n = len(positions)
    vels = []
    for j in range(n):
        xj, yj = positions[j]
        vx, vy = 0.0, 0.0
        for k in range(n):
            if k == j:
                continue
            xk, yk = positions[k]
            ux, uy = vortex_vel(xj, yj, xk, yk, kappa)
            vx += ux
            vy += uy
        vels.append((vx, vy))
    return vels


def rk4_n_vortices(positions, kappa, t_end, steps=4000):
    dt = t_end / steps
    pos = list(positions)
    n = len(pos)
    for _ in range(steps):
        k1 = n_vortex_rhs(pos, kappa)
        p2 = [(pos[i][0] + 0.5 * dt * k1[i][0], pos[i][1] + 0.5 * dt * k1[i][1]) for i in range(n)]
        k2 = n_vortex_rhs(p2, kappa)
        p3 = [(pos[i][0] + 0.5 * dt * k2[i][0], pos[i][1] + 0.5 * dt * k2[i][1]) for i in range(n)]
        k3 = n_vortex_rhs(p3, kappa)
        p4 = [(pos[i][0] + dt * k3[i][0], pos[i][1] + dt * k3[i][1]) for i in range(n)]
        k4 = n_vortex_rhs(p4, kappa)
        pos = [
            (
                pos[i][0] + (dt / 6.0) * (k1[i][0] + 2.0 * k2[i][0] + 2.0 * k3[i][0] + k4[i][0]),
                pos[i][1] + (dt / 6.0) * (k1[i][1] + 2.0 * k2[i][1] + 2.0 * k3[i][1] + k4[i][1]),
            )
            for i in range(n)
        ]
    return pos


def main():
    # 1. Verify single line vortex properties: div u = 0, curl u = 0 (r > 0), circulation = kappa
    kappa0 = 3.7
    eps = 1e-5
    max_div = 0.0
    max_curl = 0.0
    for x, y in [(1.2, -0.7), (-2.3, 1.5), (0.4, 0.9)]:
        du_dx = (vortex_vel(x + eps, y, 0, 0, kappa0)[0] - vortex_vel(x - eps, y, 0, 0, kappa0)[0]) / (2 * eps)
        dv_dy = (vortex_vel(x, y + eps, 0, 0, kappa0)[1] - vortex_vel(x, y - eps, 0, 0, kappa0)[1]) / (2 * eps)
        dv_dx = (vortex_vel(x + eps, y, 0, 0, kappa0)[1] - vortex_vel(x - eps, y, 0, 0, kappa0)[1]) / (2 * eps)
        du_dy = (vortex_vel(x, y + eps, 0, 0, kappa0)[0] - vortex_vel(x, y - eps, 0, 0, kappa0)[0]) / (2 * eps)
        max_div = max(max_div, abs(du_dx + dv_dy))
        max_curl = max(max_curl, abs(dv_dx - du_dy))

    assert max_div < 1e-9, f"div u != 0: {max_div}"
    assert max_curl < 1e-9, f"curl u != 0: {max_curl}"

    # Circulation around off-centre ellipse enclosing origin: (0.3 + 2 cos t, -0.4 + 1.3 sin t)
    M = 2000
    circ_enclosing = 0.0
    circ_outside = 0.0
    for m in range(M):
        t = 2.0 * math.pi * m / M
        dt = 2.0 * math.pi / M
        # Enclosing contour
        x = 0.3 + 2.0 * math.cos(t)
        y = -0.4 + 1.3 * math.sin(t)
        dx = -2.0 * math.sin(t) * dt
        dy = 1.3 * math.cos(t) * dt
        ux, uy = vortex_vel(x, y, 0.0, 0.0, kappa0)
        circ_enclosing += ux * dx + uy * dy
        # Non-enclosing contour centred at (5, 0) of radius 1
        xo = 5.0 + math.cos(t)
        yo = math.sin(t)
        dxo = -math.sin(t) * dt
        dyo = math.cos(t) * dt
        uxo, uyo = vortex_vel(xo, yo, 0.0, 0.0, kappa0)
        circ_outside += uxo * dxo + uyo * dyo

    assert abs(circ_enclosing - kappa0) < 1e-12
    assert abs(circ_outside) < 1e-12

    # 2. Verify instantaneous radial & tangential velocities and complex identity for many N
    a = 1.85
    kappa = 2.6
    theta0 = 0.43
    max_rad_err = 0.0
    max_omega_err = 0.0
    max_complex_err = 0.0

    for N in [1, 2, 3, 4, 5, 6, 7, 12, 25]:
        expected_omega = (N - 1) * kappa / (4.0 * math.pi * a * a)
        angles = [theta0 + 2.0 * math.pi * k / N for k in range(N)]
        positions = [(a * math.cos(th), a * math.sin(th)) for th in angles]
        vels = n_vortex_rhs(positions, kappa)

        z_list = [a * cmath.exp(1j * th) for th in angles]
        for j in range(N):
            th = angles[j]
            vx, vy = vels[j]
            v_r = vx * math.cos(th) + vy * math.sin(th)
            v_th = -vx * math.sin(th) + vy * math.cos(th)
            max_rad_err = max(max_rad_err, abs(v_r))
            max_omega_err = max(max_omega_err, abs(v_th / a - expected_omega))

            # Check complex sum identity sum_{k != j} 1/(z_j - z_k) == (N-1)/(2 z_j)
            csum = sum(1.0 / (z_list[j] - z_list[k]) for k in range(N) if k != j)
            max_complex_err = max(max_complex_err, abs(csum - (N - 1) / (2.0 * z_list[j])))

    assert max_rad_err < 1e-13
    assert max_omega_err < 1e-13
    assert max_complex_err < 1e-12

    # 3. Full time-integration check via RK4 for N = 3, 4, 5 over T_sim = 0.7 * (2*pi/Omega)
    max_traj_err = 0.0
    for N in [3, 4, 5]:
        omega = (N - 1) * kappa / (4.0 * math.pi * a * a)
        t_sim = 0.7 * (2.0 * math.pi / omega)
        init_angles = [theta0 + 2.0 * math.pi * k / N for k in range(N)]
        init_pos = [(a * math.cos(th), a * math.sin(th)) for th in init_angles]
        final_pos = rk4_n_vortices(init_pos, kappa, t_sim, steps=4000)
        for k in range(N):
            th_exact = init_angles[k] + omega * t_sim
            x_ex, y_ex = a * math.cos(th_exact), a * math.sin(th_exact)
            err = math.hypot(final_pos[k][0] - x_ex, final_pos[k][1] - y_ex)
            max_traj_err = max(max_traj_err, err)

    assert max_traj_err < 1e-10, f"RK4 trajectory error too large: {max_traj_err}"

    print("IB/2010/P2/q7B verification PASSED:")
    print(f"  single vortex max |div u|    = {max_div:.3e}")
    print(f"  single vortex max |curl u|   = {max_curl:.3e}")
    print(f"  circulation enclosing error  = {abs(circ_enclosing - kappa0):.3e}")
    print(f"  circulation outside          = {abs(circ_outside):.3e}")
    print(f"  N-vortex max |v_r|           = {max_rad_err:.3e}")
    print(f"  N-vortex max |Omega error|   = {max_omega_err:.3e}")
    print(f"  complex sum identity error   = {max_complex_err:.3e}")
    print(f"  RK4 full-motion error (N=3..5) = {max_traj_err:.3e}")


if __name__ == "__main__":
    main()
