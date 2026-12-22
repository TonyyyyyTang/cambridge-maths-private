"""Independent verification for IB/2013/P4/q18A (translating sphere in inviscid fluid)."""

import math


def phi_cart(x, y, z, U, a):
    """Velocity potential phi = -U a^3 cos(theta) / (2 r^2) = -U a^3 z / (2 r^3)."""
    r = math.sqrt(x * x + y * y + z * z)
    return -0.5 * U * (a ** 3) * z / (r ** 3)


def u_sph(r, theta, U, a):
    """Fluid velocity components (u_r, u_theta) in spherical polars."""
    factor = U * (a ** 3) / (r ** 3)
    return factor * math.cos(theta), 0.5 * factor * math.sin(theta)


def u_cart(x, y, z, U, a):
    """Fluid velocity vector (u_x, u_y, u_z) converted from (u_r, u_theta)."""
    r = math.sqrt(x * x + y * y + z * z)
    rho_cyl = math.hypot(x, y)
    cos_t = z / r
    sin_t = rho_cyl / r
    ur, ut = u_sph(r, math.atan2(rho_cyl, z), U, a)
    if rho_cyl > 0.0:
        u_rho = ur * sin_t + ut * cos_t
        ux = u_rho * (x / rho_cyl)
        uy = u_rho * (y / rho_cyl)
    else:
        ux, uy = 0.0, 0.0
    uz = ur * cos_t - ut * sin_t
    return ux, uy, uz


def test_laplace_div_curl_and_bcs():
    """Verify Laplace's equation, div(u)=0, curl(u)=0, u=grad(phi), and BCs."""
    U = 2.7
    a = 1.3
    h1 = 1e-6
    h2 = 1e-4

    # Check Laplace equation, u = grad(phi), div(u) = 0, curl(u) = 0 at interior Cartesian points
    pts = [(1.5, 0.7, 0.9), (-0.8, 1.9, -1.2), (0.4, -2.1, 2.3), (3.0, 0.5, -0.4)]
    for x, y, z in pts:
        # Laplace in Cartesian coordinates
        pxx = (phi_cart(x + h2, y, z, U, a) - 2 * phi_cart(x, y, z, U, a) + phi_cart(x - h2, y, z, U, a)) / h2**2
        pyy = (phi_cart(x, y + h2, z, U, a) - 2 * phi_cart(x, y, z, U, a) + phi_cart(x, y - h2, z, U, a)) / h2**2
        pzz = (phi_cart(x, y, z + h2, U, a) - 2 * phi_cart(x, y, z, U, a) + phi_cart(x, y, z - h2, U, a)) / h2**2
        assert abs(pxx + pyy + pzz) < 1e-7, f"Laplace residual: {pxx + pyy + pzz}"

        # u = grad(phi)
        gx = (phi_cart(x + h1, y, z, U, a) - phi_cart(x - h1, y, z, U, a)) / (2 * h1)
        gy = (phi_cart(x, y + h1, z, U, a) - phi_cart(x, y - h1, z, U, a)) / (2 * h1)
        gz = (phi_cart(x, y, z + h1, U, a) - phi_cart(x, y, z - h1, U, a)) / (2 * h1)
        ux, uy, uz = u_cart(x, y, z, U, a)
        assert abs(ux - gx) < 1e-8 and abs(uy - gy) < 1e-8 and abs(uz - gz) < 1e-8

        # div(u) = 0 and curl(u) = 0
        dux_dx = (u_cart(x + h1, y, z, U, a)[0] - u_cart(x - h1, y, z, U, a)[0]) / (2 * h1)
        duy_dy = (u_cart(x, y + h1, z, U, a)[1] - u_cart(x, y - h1, z, U, a)[1]) / (2 * h1)
        duz_dz = (u_cart(x, y, z + h1, U, a)[2] - u_cart(x, y, z - h1, U, a)[2]) / (2 * h1)
        assert abs(dux_dx + duy_dy + duz_dz) < 1e-8

        duz_dy = (u_cart(x, y + h1, z, U, a)[2] - u_cart(x, y - h1, z, U, a)[2]) / (2 * h1)
        duy_dz = (u_cart(x, y, z + h1, U, a)[1] - u_cart(x, y, z - h1, U, a)[1]) / (2 * h1)
        dux_dz = (u_cart(x, y, z + h1, U, a)[0] - u_cart(x, y, z - h1, U, a)[0]) / (2 * h1)
        duz_dx = (u_cart(x + h1, y, z, U, a)[2] - u_cart(x - h1, y, z, U, a)[2]) / (2 * h1)
        duy_dx = (u_cart(x + h1, y, z, U, a)[1] - u_cart(x - h1, y, z, U, a)[1]) / (2 * h1)
        dux_dy = (u_cart(x, y + h1, z, U, a)[0] - u_cart(x, y - h1, z, U, a)[0]) / (2 * h1)
        assert abs(duz_dy - duy_dz) < 1e-8
        assert abs(dux_dz - duz_dx) < 1e-8
        assert abs(duy_dx - dux_dy) < 1e-8

    # Check spherical polar Laplace directly
    for r, theta in [(1.6, 0.4), (2.5, 1.1), (4.2, 2.6)]:
        def phi_s(rr, tt):
            return -0.5 * U * (a ** 3) * math.cos(tt) / (rr ** 2)

        def r2_phi_r(rr):
            pr = (phi_s(rr + h1, theta) - phi_s(rr - h1, theta)) / (2 * h1)
            return rr * rr * pr

        def sin_phi_t(tt):
            pt = (phi_s(r, tt + h1) - phi_s(r, tt - h1)) / (2 * h1)
            return math.sin(tt) * pt

        term_r = (r2_phi_r(r + h2) - r2_phi_r(r - h2)) / (2 * h2 * r * r)
        term_t = (sin_phi_t(theta + h2) - sin_phi_t(theta - h2)) / (2 * h2 * r * r * math.sin(theta))
        assert abs(term_r + term_t) < 1e-6, f"Spherical Laplace residual: {term_r + term_t}"

    # Check kinematic BC u_r = U cos(theta) on r = a and far-field decay
    for i in range(21):
        theta = math.pi * i / 20.0
        ur, _ = u_sph(a, theta, U, a)
        assert abs(ur - U * math.cos(theta)) < 1e-14

        ur_far, ut_far = u_sph(1e4 * a, theta, U, a)
        assert math.hypot(ur_far, ut_far) < 1e-10


def simpson(f, a, b, n):
    """Composite Simpson's rule with even number of subintervals n."""
    assert n % 2 == 0
    h = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        coeff = 4.0 if i % 2 == 1 else 2.0
        total += coeff * f(a + i * h)
    return total * h / 3.0


def test_kinetic_energy_quadrature():
    """Verify fluid kinetic energy T_f = k M U^2 / 4 via 2D volume and surface quadrature."""
    U = 3.1
    a = 0.85
    rho_s = 2500.0
    k = 0.4
    rho_f = k * rho_s
    M = (4.0 / 3.0) * math.pi * (a ** 3) * rho_s

    # Volume integral using substitution s = a / r in (0, 1], so r = a/s, dr = -(a/s^2) ds:
    # r^2 dr = (a^3 / s^4) ds, while |u|^2 ~ (s/a)^6 * a^6 = s^6 -> integrand ~ s^2!
    def inner_s(theta):
        def integrand_s(s):
            if s == 0.0:
                return 0.0
            r = a / s
            ur, ut = u_sph(r, theta, U, a)
            return (ur * ur + ut * ut) * (a ** 3) / (s ** 4)
        return simpson(integrand_s, 0.0, 1.0, 20)

    # Integral over phi gives 2*pi
    vol_int = 2.0 * math.pi * simpson(lambda t: math.sin(t) * inner_s(t), 0.0, math.pi, 1000)
    T_f_vol = 0.5 * rho_f * vol_int

    # Surface integral via Green's first identity: T_f = -(1/2) rho_f \iint_{r=a} phi (dphi/dr) dS
    def surf_integrand(theta):
        phi_a = -0.5 * U * a * math.cos(theta)
        ur_a, _ = u_sph(a, theta, U, a)
        return phi_a * ur_a * (a ** 2) * math.sin(theta)

    T_f_surf = -0.5 * rho_f * (2.0 * math.pi) * simpson(surf_integrand, 0.0, math.pi, 1200)

    T_f_exact = k * M * (U ** 2) / 4.0
    assert abs(T_f_vol - T_f_exact) / T_f_exact < 1e-11, f"Vol KE mismatch: {T_f_vol} vs {T_f_exact}"
    assert abs(T_f_surf - T_f_exact) / T_f_exact < 1e-11, f"Surf KE mismatch: {T_f_surf} vs {T_f_exact}"


def test_unsteady_bernoulli_force_and_falling_speed():
    """Verify buoyancy + added mass via unsteady Bernoulli surface integration, and falling speed."""
    a = 0.75
    rho_s = 3200.0
    k = 0.35
    rho_f = k * rho_s
    g = 9.81
    M = (4.0 / 3.0) * math.pi * (a ** 3) * rho_s
    U = 2.4
    U_dot = 4.1

    # Unsteady Bernoulli on r = a (z measured downwards):
    # p / rho_f = const + g a cos(theta) - (dphi/dt)_x - 0.5 |u|^2
    # where (dphi/dt)_x = -(U_dot a / 2) cos(theta) - U u_z
    def force_integrand(theta):
        ur, ut = u_sph(a, theta, U, a)
        uz = ur * math.cos(theta) - ut * math.sin(theta)
        dphi_dt = -0.5 * U_dot * a * math.cos(theta) - U * uz
        p_dyn = rho_f * (g * a * math.cos(theta) - dphi_dt - 0.5 * (ur * ur + ut * ut))
        # Downward force on sphere is integral of (-p cos(theta)) dS
        return -p_dyn * math.cos(theta) * (a ** 2) * math.sin(theta)

    F_z_num = 2.0 * math.pi * simpson(force_integrand, 0.0, math.pi, 2000)
    F_z_exact = -k * M * g - 0.5 * k * M * U_dot
    assert abs(F_z_num - F_z_exact) / abs(F_z_exact) < 1e-12, f"Force mismatch: {F_z_num} vs {F_z_exact}"

    # Falling speed after distance h
    for k_test in [0.0, 0.1, 0.35, 0.75, 0.99]:
        h = 5.2
        U_formula = 2.0 * math.sqrt((1.0 - k_test) * g * h / (2.0 + k_test))

        # Check energy conservation: (1/2) M U^2 + (1/4) k M U^2 = (1 - k) M g h
        E_kin = 0.5 * M * U_formula**2 + 0.25 * k_test * M * U_formula**2
        E_pot_drop = (1.0 - k_test) * M * g * h
        assert abs(E_kin - E_pot_drop) / max(E_pot_drop, 1.0) < 1e-13

        # Check ODE integration (constant acceleration a_eff = 2(1-k)g/(2+k))
        a_eff = 2.0 * (1.0 - k_test) * g / (2.0 + k_test)
        t_fall = math.sqrt(2.0 * h / a_eff) if a_eff > 0 else 0.0
        U_ode = a_eff * t_fall
        assert abs(U_ode - U_formula) < 1e-12

    # Check limiting cases
    h = 4.0
    assert abs(2.0 * math.sqrt((1.0 - 0.0) * g * h / (2.0 + 0.0)) - math.sqrt(2.0 * g * h)) < 1e-14
    assert abs(2.0 * math.sqrt((1.0 - 1.0) * g * h / (2.0 + 1.0))) < 1e-14


if __name__ == "__main__":
    test_laplace_div_curl_and_bcs()
    test_kinetic_energy_quadrature()
    test_unsteady_bernoulli_force_and_falling_speed()
    print("ALL CHECKS PASSED for IB/2013/P4/q18A")
