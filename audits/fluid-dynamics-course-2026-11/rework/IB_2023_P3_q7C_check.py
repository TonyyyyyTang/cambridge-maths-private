"""Verification script for IB/2023/P3/q7C (potential flow past a circular cylinder)."""
import math


def phi_polar(r, th, U, a):
    return U * (r + a * a / r) * math.cos(th)


def u_polar(r, th, U, a):
    ur = U * (1.0 - (a * a) / (r * r)) * math.cos(th)
    uth = -U * (1.0 + (a * a) / (r * r)) * math.sin(th)
    return ur, uth


def u_cart(x, y, U, a):
    r = math.hypot(x, y)
    th = math.atan2(y, x)
    ur, uth = u_polar(r, th, U, a)
    ux = ur * math.cos(th) - uth * math.sin(th)
    uy = ur * math.sin(th) + uth * math.cos(th)
    return ux, uy


def pressure_cart(x, y, U, a, rho, p_inf):
    ux, uy = u_cart(x, y, U, a)
    return p_inf + 0.5 * rho * (U * U - (ux * ux + uy * uy))


def check_pde_and_euler():
    U = 2.3
    a = 1.4
    rho = 1.2
    p_inf = 101.3
    h = 1e-6

    test_polar = [(1.8, 0.4), (2.5, 1.9), (4.0, -2.3), (1.41, 2.7)]
    for r, th in test_polar:
        # 1. Check u = grad(phi) in polar coordinates
        dphi_dr = (phi_polar(r + h, th, U, a) - phi_polar(r - h, th, U, a)) / (2 * h)
        dphi_dth = (phi_polar(r, th + h, U, a) - phi_polar(r, th - h, U, a)) / (2 * h)
        ur, uth = u_polar(r, th, U, a)
        assert abs(dphi_dr - ur) < 1e-7
        assert abs(dphi_dth / r - uth) < 1e-7

        # 2. Check div(u) = (1/r) d(r u_r)/dr + (1/r) d(u_th)/dth = 0
        rur_p = (r + h) * u_polar(r + h, th, U, a)[0]
        rur_m = (r - h) * u_polar(r - h, th, U, a)[0]
        d_rur_dr = (rur_p - rur_m) / (2 * h)
        d_uth_dth = (u_polar(r, th + h, U, a)[1] - u_polar(r, th - h, U, a)[1]) / (2 * h)
        div_u = (d_rur_dr + d_uth_dth) / r
        assert abs(div_u) < 1e-7, f"div_u = {div_u}"

        # 3. Check curl(u)_z = (1/r) d(r u_th)/dr - (1/r) d(u_r)/dth = 0
        ruth_p = (r + h) * u_polar(r + h, th, U, a)[1]
        ruth_m = (r - h) * u_polar(r - h, th, U, a)[1]
        d_ruth_dr = (ruth_p - ruth_m) / (2 * h)
        d_ur_dth = (u_polar(r, th + h, U, a)[0] - u_polar(r, th - h, U, a)[0]) / (2 * h)
        curl_z = (d_ruth_dr - d_ur_dth) / r
        assert abs(curl_z) < 1e-7, f"curl_z = {curl_z}"

        # 4. Check steady Euler equation (u . grad) u + (1/rho) grad p = 0 in Cartesian coords
        x, y = r * math.cos(th), r * math.sin(th)
        ux, uy = u_cart(x, y, U, a)
        dux_dx = (u_cart(x + h, y, U, a)[0] - u_cart(x - h, y, U, a)[0]) / (2 * h)
        dux_dy = (u_cart(x, y + h, U, a)[0] - u_cart(x, y - h, U, a)[0]) / (2 * h)
        duy_dx = (u_cart(x + h, y, U, a)[1] - u_cart(x - h, y, U, a)[1]) / (2 * h)
        duy_dy = (u_cart(x, y + h, U, a)[1] - u_cart(x, y - h, U, a)[1]) / (2 * h)
        dp_dx = (pressure_cart(x + h, y, U, a, rho, p_inf) - pressure_cart(x - h, y, U, a, rho, p_inf)) / (2 * h)
        dp_dy = (pressure_cart(x, y + h, U, a, rho, p_inf) - pressure_cart(x, y - h, U, a, rho, p_inf)) / (2 * h)
        euler_x = ux * dux_dx + uy * dux_dy + dp_dx / rho
        euler_y = ux * duy_dx + uy * duy_dy + dp_dy / rho
        assert abs(euler_x) < 1e-6 and abs(euler_y) < 1e-6, f"Euler residual {(euler_x, euler_y)}"

    print("[PASS] grad(phi)=u, div(u)=0, curl(u)=0, and steady Euler equation verified.")


def check_bcs_circulation_and_surface_pressure():
    U = 3.1
    a = 0.85
    rho = 1.5
    p_inf = 50.0

    # Impermeability on r = a and surface pressure formula
    N = 1000
    dth = 2.0 * math.pi / N
    gamma_circ = 0.0
    fx = 0.0
    fy = 0.0
    r_circ = 2.1 * a

    for i in range(N):
        th = i * dth
        ur_surf, uth_surf = u_polar(a, th, U, a)
        assert abs(ur_surf) < 1e-15
        assert abs(uth_surf - (-2.0 * U * math.sin(th))) < 1e-14

        # Surface pressure
        p_bern = p_inf + 0.5 * rho * (U * U - (ur_surf ** 2 + uth_surf ** 2))
        p_form1 = p_inf + 0.5 * rho * U * U * (1.0 - 4.0 * math.sin(th) ** 2)
        p_form2 = p_inf + 0.5 * rho * U * U * (2.0 * math.cos(2.0 * th) - 1.0)
        assert abs(p_bern - p_form1) < 1e-13
        assert abs(p_form1 - p_form2) < 1e-13

        # Net force per unit length F = -int p e_r a dth (d'Alembert paradox)
        fx += -p_form1 * math.cos(th) * a * dth
        fy += -p_form1 * math.sin(th) * a * dth

        # Circulation around circle r = r_circ
        _, uth_c = u_polar(r_circ, th, U, a)
        gamma_circ += uth_c * r_circ * dth

    assert abs(gamma_circ) < 1e-12, f"Circulation != 0: {gamma_circ}"
    assert abs(fx) < 1e-11 and abs(fy) < 1e-11, f"Net force != 0: {(fx, fy)}"

    # Far-field uniform flow check
    for th in [0.0, 0.7, 2.2, -1.1]:
        r_big = 1e6 * a
        ux, uy = u_cart(r_big * math.cos(th), r_big * math.sin(th), U, a)
        assert abs(ux - U) < 1e-10 and abs(uy) < 1e-10

    # Key surface pressure values: stagnation (0, pi) and top/bottom (+-pi/2)
    p_stag = p_inf + 0.5 * rho * U * U * (1.0 - 4.0 * math.sin(0.0) ** 2)
    p_top = p_inf + 0.5 * rho * U * U * (1.0 - 4.0 * math.sin(math.pi / 2) ** 2)
    assert abs(p_stag - (p_inf + 0.5 * rho * U * U)) < 1e-13
    assert abs(p_top - (p_inf - 1.5 * rho * U * U)) < 1e-13

    print("[PASS] Impermeability, zero circulation, far-field limit, surface pressure, and zero net force verified.")


if __name__ == "__main__":
    check_pde_and_euler()
    check_bcs_circulation_and_surface_pressure()
    print("ALL CHECKS PASSED FOR IB/2023/P3/q7C")
