#!/usr/bin/env python3
"""Independent verification script for IB/2007/P4/q18D (Vorticity equation & 2D line vortices).
Uses Python standard library only.
"""
import math


def d1_4th(f, x, eps):
    """4th-order central difference derivative."""
    return (f(x - 2 * eps) - 8.0 * f(x - eps) + 8.0 * f(x + eps) - f(x + 2 * eps)) / (12.0 * eps)


def check_vorticity_equation_3d_and_2d():
    """Verify 3D vorticity equation D(omega)/Dt = (omega.grad)u and 2D reduction D(omega)/Dt = 0."""
    # Construct an exact divergence-free 3D field u = curl(A)
    def vec_pot(x, y, z):
        Ax = math.sin(0.9 * y + 0.4 * z) + 0.3 * math.cos(0.7 * x - 0.5 * z)
        Ay = math.cos(0.8 * x - 0.6 * z) - 0.4 * math.sin(0.5 * y + 0.3 * x)
        Az = 0.6 * math.sin(0.7 * x + 0.5 * y) + 0.2 * math.cos(0.4 * z - 0.8 * y)
        return Ax, Ay, Az

    eps = 1e-3

    def curl_of(F, x, y, z, h):
        dFz_dy = d1_4th(lambda Y: F(x, Y, z)[2], y, h)
        dFy_dz = d1_4th(lambda Z: F(x, y, Z)[1], z, h)
        dFx_dz = d1_4th(lambda Z: F(x, y, Z)[0], z, h)
        dFz_dx = d1_4th(lambda X: F(X, y, z)[2], x, h)
        dFy_dx = d1_4th(lambda X: F(X, y, z)[1], x, h)
        dFx_dy = d1_4th(lambda Y: F(x, Y, z)[0], y, h)
        return (dFz_dy - dFy_dz, dFx_dz - dFz_dx, dFy_dx - dFx_dy)

    def u_3d(x, y, z):
        return curl_of(vec_pot, x, y, z, 1e-3)

    def pressure(x, y, z):
        return 1.7 * math.sin(0.6 * x + 0.3 * y - 0.5 * z) + 0.4 * math.exp(-0.1 * (x * x + y * y + z * z))

    rho = 1.25

    def euler_ut(x, y, z):
        u, v, w = u_3d(x, y, z)
        h = 1e-3
        ux = d1_4th(lambda X: u_3d(X, y, z)[0], x, h)
        uy = d1_4th(lambda Y: u_3d(x, Y, z)[0], y, h)
        uz = d1_4th(lambda Z: u_3d(x, y, Z)[0], z, h)
        vx = d1_4th(lambda X: u_3d(X, y, z)[1], x, h)
        vy = d1_4th(lambda Y: u_3d(x, Y, z)[1], y, h)
        vz = d1_4th(lambda Z: u_3d(x, y, Z)[1], z, h)
        wx = d1_4th(lambda X: u_3d(X, y, z)[2], x, h)
        wy = d1_4th(lambda Y: u_3d(x, Y, z)[2], y, h)
        wz = d1_4th(lambda Z: u_3d(x, y, Z)[2], z, h)

        px = d1_4th(lambda X: pressure(X, y, z), x, h)
        py = d1_4th(lambda Y: pressure(x, Y, z), y, h)
        pz = d1_4th(lambda Z: pressure(x, y, Z), z, h)

        ut = -(u * ux + v * uy + w * uz) - px / rho
        vt = -(u * vx + v * vy + w * vz) - py / rho
        wt = -(u * wx + v * wy + w * wz) - pz / rho
        return ut, vt, wt

    def omega_3d(x, y, z):
        return curl_of(u_3d, x, y, z, 1e-3)

    pt = (0.4, -0.7, 0.9)
    x, y, z = pt
    u, v, w = u_3d(x, y, z)
    om = omega_3d(x, y, z)
    # Check div(u) = 0
    div_u = (
        d1_4th(lambda X: u_3d(X, y, z)[0], x, eps)
        + d1_4th(lambda Y: u_3d(x, Y, z)[1], y, eps)
        + d1_4th(lambda Z: u_3d(x, y, Z)[2], z, eps)
    )
    assert abs(div_u) < 1e-9

    om_t = curl_of(euler_ut, x, y, z, 2e-3)

    res = []
    for k in range(3):
        dom_dx = d1_4th(lambda X: omega_3d(X, y, z)[k], x, 2e-3)
        dom_dy = d1_4th(lambda Y: omega_3d(x, Y, z)[k], y, 2e-3)
        dom_dz = d1_4th(lambda Z: omega_3d(x, y, Z)[k], z, 2e-3)
        du_dx = d1_4th(lambda X: u_3d(X, y, z)[k], x, 2e-3)
        du_dy = d1_4th(lambda Y: u_3d(x, Y, z)[k], y, 2e-3)
        du_dz = d1_4th(lambda Z: u_3d(x, y, Z)[k], z, 2e-3)
        lhs = om_t[k] + u * dom_dx + v * dom_dy + w * dom_dz
        rhs = om[0] * du_dx + om[1] * du_dy + om[2] * du_dz
        res.append(abs(lhs - rhs))
    max_res_3d = max(res)
    assert max_res_3d < 1e-6, f"3D vorticity eq residual too large: {max_res_3d}"
    print(f"[PASS] 3D vorticity equation D(omega)/Dt = (omega.grad)u: max residual = {max_res_3d:.3e}")

    # 2D check: streamfunction psi(x, y) => u = psi_y, v = -psi_x, w = 0 => (omega.grad)u = 0, D(omega)/Dt = 0
    def psi_2d(X, Y):
        return math.sin(1.1 * X + 0.4 * Y) + 0.6 * math.cos(0.7 * X - 0.9 * Y)

    def u_2d(X, Y):
        return d1_4th(lambda yy: psi_2d(X, yy), Y, 1e-3), -d1_4th(lambda xx: psi_2d(xx, Y), X, 1e-3)

    def p_2d(X, Y):
        return 0.9 * math.sin(0.8 * X - 0.5 * Y)

    def ut_2d(X, Y):
        uu, vv = u_2d(X, Y)
        ux = d1_4th(lambda xx: u_2d(xx, Y)[0], X, 1e-3)
        uy = d1_4th(lambda yy: u_2d(X, yy)[0], Y, 1e-3)
        vx = d1_4th(lambda xx: u_2d(xx, Y)[1], X, 1e-3)
        vy = d1_4th(lambda yy: u_2d(X, yy)[1], Y, 1e-3)
        px = d1_4th(lambda xx: p_2d(xx, Y), X, 1e-3)
        py = d1_4th(lambda yy: p_2d(X, yy), Y, 1e-3)
        return -(uu * ux + vv * uy) - px / rho, -(uu * vx + vv * vy) - py / rho

    def om_2d(X, Y):
        vx = d1_4th(lambda xx: u_2d(xx, Y)[1], X, 1e-3)
        uy = d1_4th(lambda yy: u_2d(X, yy)[0], Y, 1e-3)
        return vx - uy

    x0, y0 = 0.5, -0.3
    uu, vv = u_2d(x0, y0)
    om_t2 = d1_4th(lambda xx: ut_2d(xx, y0)[1], x0, 2e-3) - d1_4th(lambda yy: ut_2d(x0, yy)[0], y0, 2e-3)
    om_x2 = d1_4th(lambda xx: om_2d(xx, y0), x0, 2e-3)
    om_y2 = d1_4th(lambda yy: om_2d(x0, yy), y0, 2e-3)
    res_2d = abs(om_t2 + uu * om_x2 + vv * om_y2)
    assert res_2d < 1e-6, f"2D D(omega)/Dt residual too large: {res_2d}"
    print(f"[PASS] 2D vorticity advection D(omega)/Dt = 0: residual = {res_2d:.3e}")


def vortex_vel(x, y, xk, yk, gamma):
    """Velocity induced at (x, y) by a 2D line vortex of circulation gamma at (xk, yk)."""
    dx = x - xk
    dy = y - yk
    r2 = dx * dx + dy * dy
    fac = gamma / (2.0 * math.pi * r2)
    return -fac * dy, fac * dx


def line_integral_circulation(vel_func, xc, yc, radius, N=2000):
    """Numerical anticlockwise circulation integral around circle centred at (xc, yc)."""
    dth = 2.0 * math.pi / N
    total = 0.0
    for i in range(N):
        th = (i + 0.5) * dth
        x = xc + radius * math.cos(th)
        y = yc + radius * math.sin(th)
        u, v = vel_func(x, y)
        # tangent vector dx = (-R sin th, R cos th) dth
        total += (-u * math.sin(th) + v * math.cos(th)) * radius * dth
    return total


def regular_velocity_at_vortex(vel_func, x0, y0, delta=1e-4, N=64):
    """Average velocity on small circle around (x0, y0) extracts non-singular self-free velocity."""
    su, sv = 0.0, 0.0
    for i in range(N):
        th = 2.0 * math.pi * i / N
        u, v = vel_func(x0 + delta * math.cos(th), y0 + delta * math.sin(th))
        su += u
        sv += v
    return su / N, sv / N


def check_half_plane_wall():
    """Verify image system for a line vortex near a rigid plane wall y = 0."""
    Gamma = 3.7
    x0, b = 0.4, 1.3

    def vel(x, y):
        u1, v1 = vortex_vel(x, y, x0, b, Gamma)
        u2, v2 = vortex_vel(x, y, x0, -b, -Gamma)
        return u1 + u2, v1 + v2

    # 1. Impermeability on wall y = 0
    max_v_wall = max(abs(vel(x, 0.0)[1]) for x in [-5.0, -1.2, 0.0, 0.4, 2.3, 10.0])
    assert max_v_wall < 1e-15

    # 2. Incompressibility and irrotationality in y > 0 away from (x0, b)
    eps = 1e-5
    for px, py in [(1.5, 0.7), (-0.8, 2.1), (0.4, 3.0)]:
        ux = d1_4th(lambda X: vel(X, py)[0], px, eps)
        vy = d1_4th(lambda Y: vel(px, Y)[1], py, eps)
        vx = d1_4th(lambda X: vel(X, py)[1], px, eps)
        uy = d1_4th(lambda Y: vel(px, Y)[0], py, eps)
        assert abs(ux + vy) < 1e-10
        assert abs(vx - uy) < 1e-10

    # 3. Circulation around (x0, b) equals Gamma, and around a non-enclosing loop equals 0
    circ_vortex = line_integral_circulation(vel, x0, b, 0.25)
    circ_empty = line_integral_circulation(vel, x0 + 2.0, b + 0.5, 0.25)
    assert abs(circ_vortex - Gamma) < 1e-12
    assert abs(circ_empty) < 1e-12

    # 4. Vortex advection velocity equals (Gamma/(4*pi*b), 0)
    u_reg, v_reg = regular_velocity_at_vortex(vel, x0, b)
    u_expected = Gamma / (4.0 * math.pi * b)
    assert abs(u_reg - u_expected) < 1e-10 and abs(v_reg) < 1e-10
    print(f"[PASS] Half-plane wall: max |v(x,0)| = {max_v_wall:.3e}, circ = {circ_vortex:.6f} (Gamma={Gamma}), u_vortex = {u_reg:.8f} (expected {u_expected:.8f})")


def check_quarter_plane_and_trajectory():
    """Verify 4-vortex image system in quarter-plane and integrate trajectory via RK4."""
    Gamma = 2.9
    x_init, y_init = 0.65, 4.5

    def quarter_vel_field(x, y, x0, y0):
        u1, v1 = vortex_vel(x, y, x0, y0, Gamma)
        u2, v2 = vortex_vel(x, y, x0, -y0, -Gamma)
        u3, v3 = vortex_vel(x, y, -x0, y0, -Gamma)
        u4, v4 = vortex_vel(x, y, -x0, -y0, Gamma)
        return u1 + u2 + u3 + u4, v1 + v2 + v3 + v4

    # 1. Check wall boundary conditions on x=0 (y>0) and y=0 (x>0)
    max_v_y0 = max(abs(quarter_vel_field(x, 0.0, x_init, y_init)[1]) for x in [0.1, 0.7, 2.0, 8.0])
    max_u_x0 = max(abs(quarter_vel_field(0.0, y, x_init, y_init)[0]) for y in [0.1, 0.7, 2.0, 8.0])
    assert max_v_y0 < 1e-15 and max_u_x0 < 1e-15

    # 2. Check incompressibility, irrotationality, and circulation in Q
    eps = 1e-5
    for px, py in [(1.5, 1.2), (3.0, 0.8), (0.5, 2.0)]:
        ux = d1_4th(lambda X: quarter_vel_field(X, py, x_init, y_init)[0], px, eps)
        vy = d1_4th(lambda Y: quarter_vel_field(px, Y, x_init, y_init)[1], py, eps)
        vx = d1_4th(lambda X: quarter_vel_field(X, py, x_init, y_init)[1], px, eps)
        uy = d1_4th(lambda Y: quarter_vel_field(px, Y, x_init, y_init)[0], py, eps)
        assert abs(ux + vy) < 1e-10
        assert abs(vx - uy) < 1e-10

    circ = line_integral_circulation(lambda x, y: quarter_vel_field(x, y, x_init, y_init), x_init, y_init, 0.2)
    assert abs(circ - Gamma) < 1e-12

    # 3. Verify vortex ODE formula against regular velocity extracted from 4-vortex field
    def vortex_ode(x0, y0):
        r2 = x0 * x0 + y0 * y0
        dx = (Gamma / (4.0 * math.pi)) * (x0 * x0) / (y0 * r2)
        dy = -(Gamma / (4.0 * math.pi)) * (y0 * y0) / (x0 * r2)
        return dx, dy

    for xt, yt in [(0.65, 4.5), (1.3, 1.3), (2.7, 0.85)]:
        ur, vr = regular_velocity_at_vortex(lambda x, y: quarter_vel_field(x, y, xt, yt), xt, yt)
        uo, vo = vortex_ode(xt, yt)
        assert abs(ur - uo) < 1e-9 and abs(vr - vo) < 1e-9

    # 4. Integrate trajectory via RK4 from (x_init, y_init) rounding the corner out to large x
    x0, y0 = x_init, y_init
    r0 = math.hypot(x0, y0)
    th0 = math.atan2(y0, x0)
    inv_target = r0 * math.sin(2.0 * th0)  # = 2*x0*y0 / sqrt(x0^2 + y0^2)
    inv_cart_target = 1.0 / (x0 * x0) + 1.0 / (y0 * y0)

    dt = 0.005
    steps = 4000
    max_inv_err = 0.0
    max_cart_err = 0.0
    min_r = r0
    for _ in range(steps):
        k1x, k1y = vortex_ode(x0, y0)
        k2x, k2y = vortex_ode(x0 + 0.5 * dt * k1x, y0 + 0.5 * dt * k1y)
        k3x, k3y = vortex_ode(x0 + 0.5 * dt * k2x, y0 + 0.5 * dt * k2y)
        k4x, k4y = vortex_ode(x0 + dt * k3x, y0 + dt * k3y)
        x0 += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        y0 += (dt / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)

        r = math.hypot(x0, y0)
        th = math.atan2(y0, x0)
        min_r = min(min_r, r)
        max_inv_err = max(max_inv_err, abs(r * math.sin(2.0 * th) - inv_target))
        max_cart_err = max(max_cart_err, abs((1.0 / (x0 * x0) + 1.0 / (y0 * y0)) - inv_cart_target))

    # Closest approach occurs at theta = pi/4 where r_min = inv_target
    assert max_inv_err < 1e-11, f"r*sin(2*theta) drifted by {max_inv_err}"
    assert max_cart_err < 1e-11
    assert abs(min_r - inv_target) < 1e-5
    # Verify final y0 approaches asymptotic wall distance d = 1/sqrt(1/x_init^2 + 1/y_init^2) = inv_target / 2
    d_asym = 0.5 * inv_target
    assert x0 > 3.0 and abs(y0 - d_asym) < 0.02
    print(
        f"[PASS] Quarter-plane images & RK4 trajectory: max wall slip = {max(max_v_y0, max_u_x0):.3e}, "
        f"max |r*sin(2*theta) - const| = {max_inv_err:.3e}, r_min = {min_r:.6f} (expected {inv_target:.6f}), "
        f"end pos = ({x0:.3f}, {y0:.4f}) -> y_asym = {d_asym:.4f}"
    )


if __name__ == "__main__":
    check_vorticity_equation_3d_and_2d()
    check_half_plane_wall()
    check_quarter_plane_and_trajectory()
    print("ALL CHECKS PASSED FOR IB/2007/P4/q18D")
