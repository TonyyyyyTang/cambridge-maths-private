#!/usr/bin/env python3
"""Independent verification script for IB/2002/P4/q16C (Fluid Dynamics).

Checks:
1. Vorticity equation D(omega)/Dt = 0 and vector identity (u.grad)u = grad(|u|^2/2) - u x omega
   on a nontrivial 2D rotational inviscid flow (axisymmetric Gaussian vortex).
2. Point-vortex velocity field: incompressibility, irrotationality away from the
   singularity, and circulation integral oint u.dx = kappa (around enclosing curves)
   and 0 (around non-enclosing curves).
3. Two-vortex coupled ODEs integrated via RK4 for:
   (a) unequal strengths kappa_1 != kappa_2 (both signs), checking conservation of
       q = kappa_1*x_1 + kappa_2*x_2 and |x_2 - x_1| and angular rate (k1+k2)/(2*pi*d^2);
   (b) vortex dipole kappa_2 = -kappa_1, checking constant q, constant separation,
       and steady translation speed |kappa_1|/(2*pi*d);
   (c) equal strengths kappa_1 = kappa_2 = kappa starting at (a,0) and (-a,0)
       (tested for both signs of kappa and a), verifying RK4 trajectory and exact
       ODE residuals against x_1(t) = (a cos(Omega t), a sin(Omega t)), x_2(t) = -x_1(t)
       with Omega = kappa / (4 * pi * a^2).
"""

import math


def vortex_vel(x, y, x0, y0, kappa):
    dx = x - x0
    dy = y - y0
    r2 = dx * dx + dy * dy
    fac = kappa / (2.0 * math.pi * r2)
    return (-fac * dy, fac * dx)


def test_2d_vorticity_equation_and_identity():
    """Verify (u.grad)u = grad(|u|^2/2) - u x omega and D(omega_z)/Dt = 0 on a smooth 2D vortex."""
    # Steady 2D rotational flow u = Omega_f(r) (-y, x) with Omega_f(r) = exp(-r^2)
    def u_field(x, y):
        r2 = x * x + y * y
        om = math.exp(-r2)
        return (-om * y, om * x)

    def omega_z(x, y):
        r2 = x * x + y * y
        # d(v)/dx - d(u)/dy = 2*(1 - r^2)*exp(-r^2)
        return 2.0 * (1.0 - r2) * math.exp(-r2)

    h = 1e-6
    for x, y in [(0.4, 0.7), (-0.9, 0.3), (1.2, -0.5)]:
        u, v = u_field(x, y)
        ux = (u_field(x + h, y)[0] - u_field(x - h, y)[0]) / (2.0 * h)
        uy = (u_field(x, y + h)[0] - u_field(x, y - h)[0]) / (2.0 * h)
        vx = (u_field(x + h, y)[1] - u_field(x - h, y)[1]) / (2.0 * h)
        vy = (u_field(x, y + h)[1] - u_field(x, y - h)[1]) / (2.0 * h)

        # Incompressibility and vorticity check
        assert abs(ux + vy) < 1e-9
        wz_num = vx - uy
        wz = omega_z(x, y)
        assert abs(wz_num - wz) < 1e-8

        # Vector identity: (u.grad)u == grad(|u|^2/2) - u x omega
        # Note u x (0,0,wz) = (v*wz, -u*wz, 0)
        adv_x = u * ux + v * uy
        adv_y = u * vx + v * vy

        speed2 = lambda xx, yy: u_field(xx, yy)[0] ** 2 + u_field(xx, yy)[1] ** 2
        g_x = 0.5 * (speed2(x + h, y) - speed2(x - h, y)) / (2.0 * h)
        g_y = 0.5 * (speed2(x, y + h) - speed2(x, y - h)) / (2.0 * h)

        rhs_x = g_x - v * wz
        rhs_y = g_y - (-u * wz)
        assert abs(adv_x - rhs_x) < 1e-8
        assert abs(adv_y - rhs_y) < 1e-8

        # Material derivative D(omega_z)/Dt = u * dw/dx + v * dw/dy = 0 (steady)
        wx = (omega_z(x + h, y) - omega_z(x - h, y)) / (2.0 * h)
        wy = (omega_z(x, y + h) - omega_z(x, y - h)) / (2.0 * h)
        assert abs(u * wx + v * wy) < 1e-8

    print("PASS: 2D Euler vector identity and D(omega)/Dt = 0 verified.")


def test_point_vortex_field():
    x0, y0, kappa = 0.3, -0.4, 2.7
    h = 1e-6

    # 1. Incompressibility and irrotationality for (x, y) != (x0, y0)
    for x, y in [(1.5, 0.2), (-0.8, 1.1), (0.3, 0.9), (-1.2, -1.7)]:
        ux = (vortex_vel(x + h, y, x0, y0, kappa)[0] - vortex_vel(x - h, y, x0, y0, kappa)[0]) / (2.0 * h)
        uy = (vortex_vel(x, y + h, x0, y0, kappa)[0] - vortex_vel(x, y - h, x0, y0, kappa)[0]) / (2.0 * h)
        vx = (vortex_vel(x + h, y, x0, y0, kappa)[1] - vortex_vel(x - h, y, x0, y0, kappa)[1]) / (2.0 * h)
        vy = (vortex_vel(x, y + h, x0, y0, kappa)[1] - vortex_vel(x, y - h, x0, y0, kappa)[1]) / (2.0 * h)
        assert abs(ux + vy) < 1e-8
        assert abs(vx - uy) < 1e-8

    # 2. Circulation around an off-centre ellipse enclosing (x0, y0) -> kappa
    N = 1000
    dth = 2.0 * math.pi / N
    circ_enclosing = 0.0
    for i in range(N):
        th = i * dth
        # Ellipse centred at (0.5, -0.2) with semi-axes (1.4, 0.9) enclosing (0.3, -0.4)
        x = 0.5 + 1.4 * math.cos(th)
        y = -0.2 + 0.9 * math.sin(th)
        dx_dth = -1.4 * math.sin(th)
        dy_dth = 0.9 * math.cos(th)
        u, v = vortex_vel(x, y, x0, y0, kappa)
        circ_enclosing += (u * dx_dth + v * dy_dth) * dth
    assert abs(circ_enclosing - kappa) < 1e-12, f"Circulation mismatch: {circ_enclosing} vs {kappa}"

    # 3. Circulation around a circle NOT enclosing (x0, y0) -> 0
    circ_outside = 0.0
    for i in range(N):
        th = i * dth
        x = 3.0 + 0.6 * math.cos(th)
        y = 2.0 + 0.6 * math.sin(th)
        dx_dth = -0.6 * math.sin(th)
        dy_dth = 0.6 * math.cos(th)
        u, v = vortex_vel(x, y, x0, y0, kappa)
        circ_outside += (u * dx_dth + v * dy_dth) * dth
    assert abs(circ_outside) < 1e-12

    print("PASS: Point vortex field (div u = 0, curl u = 0 away from core, circulation = kappa).")


def rhs_two_vortices(state, k1, k2):
    x1, y1, x2, y2 = state
    u1, v1 = vortex_vel(x1, y1, x2, y2, k2)
    u2, v2 = vortex_vel(x2, y2, x1, y1, k1)
    return (u1, v1, u2, v2)


def rk4_integrate(state0, k1, k2, dt, steps):
    s = state0
    for _ in range(steps):
        f1 = rhs_two_vortices(s, k1, k2)
        s2 = tuple(s[i] + 0.5 * dt * f1[i] for i in range(4))
        f2 = rhs_two_vortices(s2, k1, k2)
        s3 = tuple(s[i] + 0.5 * dt * f2[i] for i in range(4))
        f3 = rhs_two_vortices(s3, k1, k2)
        s4 = tuple(s[i] + dt * f3[i] for i in range(4))
        f4 = rhs_two_vortices(s4, k1, k2)
        s = tuple(s[i] + (dt / 6.0) * (f1[i] + 2.0 * f2[i] + 2.0 * f3[i] + f4[i]) for i in range(4))
    return s


def test_two_vortex_conservation_and_dipole():
    # Case A: general unequal strengths k1 != k2 (opposite signs, non-zero sum)
    k1, k2 = 3.1, -1.4
    s0 = (1.2, -0.5, -0.7, 0.9)
    q0 = (k1 * s0[0] + k2 * s0[2], k1 * s0[1] + k2 * s0[3])
    d0 = math.hypot(s0[2] - s0[0], s0[3] - s0[1])

    s = s0
    dt = 0.002
    for step in range(1, 501):
        s = rk4_integrate(s, k1, k2, dt, 1)
        t = step * dt
        q = (k1 * s[0] + k2 * s[2], k1 * s[1] + k2 * s[3])
        d = math.hypot(s[2] - s[0], s[3] - s[1])
        assert math.hypot(q[0] - q0[0], q[1] - q0[1]) < 1e-11
        assert abs(d - d0) < 1e-11

        # Also verify exact general rotation of r = x2 - x1 at rate (k1+k2)/(2*pi*d0^2)
        omega_gen = (k1 + k2) / (2.0 * math.pi * d0 * d0)
        rx0, ry0 = s0[2] - s0[0], s0[3] - s0[1]
        rx_exp = rx0 * math.cos(omega_gen * t) - ry0 * math.sin(omega_gen * t)
        ry_exp = rx0 * math.sin(omega_gen * t) + ry0 * math.cos(omega_gen * t)
        assert math.hypot((s[2] - s[0]) - rx_exp, (s[3] - s[1]) - ry_exp) < 1e-10

    # Case B: vortex dipole k2 = -k1 (steady linear translation)
    k1_d, k2_d = 2.5, -2.5
    s0_d = (0.0, 1.0, 0.0, -1.0)  # separation d = 2 along y
    s_d = rk4_integrate(s0_d, k1_d, k2_d, 0.002, 500)  # t = 1.0
    t_d = 1.0
    # Vortex 2 at (0,-1) with k2=-2.5 pushes vortex 1 at (0,1) in +x with speed 2.5/(4*pi)
    v_dipole = 2.5 / (2.0 * math.pi * 2.0)
    assert abs(s_d[0] - v_dipole * t_d) < 1e-12
    assert abs(s_d[1] - 1.0) < 1e-12
    assert abs(s_d[2] - v_dipole * t_d) < 1e-12
    assert abs(s_d[3] - (-1.0)) < 1e-12

    print("PASS: Conservation of q and |x2 - x1| verified for general strengths and dipole.")


def test_equal_vortices_exact_solution():
    for kappa, a in [(4.0, 1.5), (-3.2, 0.8), (2.5, -1.2)]:
        omega = kappa / (4.0 * math.pi * a * a)
        s0 = (a, 0.0, -a, 0.0)
        dt = 0.005
        steps = 2000  # T_total = 10.0
        s = s0

        for step in range(1, steps + 1):
            s = rk4_integrate(s, kappa, kappa, dt, 1)
            t = step * dt
            x1_exp = a * math.cos(omega * t)
            y1_exp = a * math.sin(omega * t)
            x2_exp = -x1_exp
            y2_exp = -y1_exp

            err = max(
                abs(s[0] - x1_exp),
                abs(s[1] - y1_exp),
                abs(s[2] - x2_exp),
                abs(s[3] - y2_exp),
            )
            assert err < 1e-10, f"Trajectory mismatch at t={t}: err={err}"

            # Direct exact ODE residual check at every 200th step
            if step % 200 == 0:
                dx1_dt = -a * omega * math.sin(omega * t)
                dy1_dt = a * omega * math.cos(omega * t)
                dx2_dt = -dx1_dt
                dy2_dt = -dy1_dt
                u1, v1, u2, v2 = rhs_two_vortices((x1_exp, y1_exp, x2_exp, y2_exp), kappa, kappa)
                assert abs(dx1_dt - u1) < 1e-14
                assert abs(dy1_dt - v1) < 1e-14
                assert abs(dx2_dt - u2) < 1e-14
                assert abs(dy2_dt - v2) < 1e-14

    print("PASS: Equal-strength orbit x1(t)=(a cos(Omega t), a sin(Omega t)), x2=-x1 verified.")


if __name__ == "__main__":
    test_2d_vorticity_equation_and_identity()
    test_point_vortex_field()
    test_two_vortex_conservation_and_dipole()
    test_equal_vortices_exact_solution()
    print("ALL CHECKS PASSED FOR IB/2002/P4/q16C.")
