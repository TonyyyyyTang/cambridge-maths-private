"""Independent verification for IB/2006/P1/q17A (3D point source above rigid plane z=0)."""

import math


def phi(x, y, z, m, a):
    r1 = math.sqrt(x * x + y * y + (z - a) ** 2)
    r2 = math.sqrt(x * x + y * y + (z + a) ** 2)
    return -(m / (4.0 * math.pi)) * (1.0 / r1 + 1.0 / r2)


def grad_phi_exact(x, y, z, m, a):
    r1_3 = (x * x + y * y + (z - a) ** 2) ** 1.5
    r2_3 = (x * x + y * y + (z + a) ** 2) ** 1.5
    c = m / (4.0 * math.pi)
    ux = c * (x / r1_3 + x / r2_3)
    uy = c * (y / r1_3 + y / r2_3)
    uz = c * ((z - a) / r1_3 + (z + a) / r2_3)
    return ux, uy, uz


def simpson(f, lo, hi, n=2000):
    assert n % 2 == 0
    h = (hi - lo) / n
    s = f(lo) + f(hi)
    for i in range(1, n):
        s += (4.0 if i % 2 == 1 else 2.0) * f(lo + i * h)
    return s * h / 3.0


def main():
    params = [
        (2.5, 1.3, 1.7),   # (m, a, rho)
        (-1.8, 0.7, 2.2),  # sink (m < 0): still attractive!
        (4.0, 2.1, 0.9),
    ]

    eps1 = 1e-5
    eps2 = 1e-4

    for m, a, rho in params:
        # 1. Verify Laplace's equation nabla^2 phi = 0 at interior points in z > 0, x != x_s
        test_pts = [
            (0.6, -0.4, 0.5 * a),
            (1.2, 0.8, 1.7 * a),
            (0.0, 0.5 * a, a),
            (2.3, -1.5, 0.2 * a),
        ]
        for x, y, z in test_pts:
            p0 = phi(x, y, z, m, a)
            d2x = (phi(x + eps2, y, z, m, a) - 2.0 * p0 + phi(x - eps2, y, z, m, a)) / (eps2 ** 2)
            d2y = (phi(x, y + eps2, z, m, a) - 2.0 * p0 + phi(x, y - eps2, z, m, a)) / (eps2 ** 2)
            d2z = (phi(x, y, z + eps2, m, a) - 2.0 * p0 + phi(x, y, z - eps2, m, a)) / (eps2 ** 2)
            lap = d2x + d2y + d2z
            assert abs(lap) < 1e-5, f"Laplace residual too large: {lap}"

            # Also verify div(grad phi) = 0 directly via first differences of grad_phi_exact
            dux_dx = (grad_phi_exact(x + eps1, y, z, m, a)[0] - grad_phi_exact(x - eps1, y, z, m, a)[0]) / (2.0 * eps1)
            duy_dy = (grad_phi_exact(x, y + eps1, z, m, a)[1] - grad_phi_exact(x, y - eps1, z, m, a)[1]) / (2.0 * eps1)
            duz_dz = (grad_phi_exact(x, y, z + eps1, m, a)[2] - grad_phi_exact(x, y, z - eps1, m, a)[2]) / (2.0 * eps1)
            assert abs(dux_dx + duy_dy + duz_dz) < 1e-7

            # Also check exact gradient vs finite differences
            ux_fd = (phi(x + eps1, y, z, m, a) - phi(x - eps1, y, z, m, a)) / (2.0 * eps1)
            uy_fd = (phi(x, y + eps1, z, m, a) - phi(x, y - eps1, z, m, a)) / (2.0 * eps1)
            uz_fd = (phi(x, y, z + eps1, m, a) - phi(x, y, z - eps1, m, a)) / (2.0 * eps1)
            ux, uy, uz = grad_phi_exact(x, y, z, m, a)
            assert abs(ux - ux_fd) < 1e-8
            assert abs(uy - uy_fd) < 1e-8
            assert abs(uz - uz_fd) < 1e-8

        # 2. Verify impermeability d(phi)/dz = 0 on z = 0 and horizontal velocity formula
        for x, y in [(0.0, 0.0), (0.5, 0.0), (0.8, -1.1), (3.0, 2.0)]:
            uz_fd = (phi(x, y, eps1, m, a) - phi(x, y, -eps1, m, a)) / (2.0 * eps1)
            ux, uy, uz = grad_phi_exact(x, y, 0.0, m, a)
            assert abs(uz_fd) < 1e-12
            assert abs(uz) < 1e-15

            r = math.hypot(x, y)
            ur_formula = m * r / (2.0 * math.pi * (r * r + a * a) ** 1.5)
            speed_exact = math.hypot(ux, uy)
            assert abs(speed_exact - abs(ur_formula)) < 1e-13

        # 3. Verify source flux = m through a small sphere of radius eps_s around (0, 0, a)
        # By axisymmetry, flux = 2*pi * eps_s^2 * int_0^pi u . e_R * sin(theta) d(theta)
        eps_s = 0.02 * a
        def flux_integrand(theta):
            x = eps_s * math.sin(theta)
            z = a + eps_s * math.cos(theta)
            ux, _, uz = grad_phi_exact(x, 0.0, z, m, a)
            u_dot_n = ux * math.sin(theta) + uz * math.cos(theta)
            return 2.0 * math.pi * (eps_s ** 2) * u_dot_n * math.sin(theta)

        flux_source = simpson(flux_integrand, 0.0, math.pi, n=1000)
        assert abs(flux_source - m) < 1e-11, f"Source flux mismatch: {flux_source} vs {m}"

        # Also check flux through a large hemisphere of radius R_big in z >= 0 equals m
        R_big = 50.0 * a
        def hemi_integrand(theta):
            x = R_big * math.sin(theta)
            z = R_big * math.cos(theta)
            ux, _, uz = grad_phi_exact(x, 0.0, z, m, a)
            u_dot_n = ux * math.sin(theta) + uz * math.cos(theta)
            return 2.0 * math.pi * (R_big ** 2) * u_dot_n * math.sin(theta)

        flux_hemi = simpson(hemi_integrand, 0.0, 0.5 * math.pi, n=1000)
        assert abs(flux_hemi - m) < 1e-10, f"Hemisphere flux mismatch: {flux_hemi} vs {m}"

        # 4. Verify hydrodynamic pressure on z=0 and direct quadrature of force F_z
        # p_inf - p(r, 0) = rho * m^2 * r^2 / (8 * pi^2 * (r^2 + a^2)^3)
        # Substitute r = a * tan(alpha), dr = a * sec^2(alpha) d(alpha), alpha in [0, pi/2]
        def force_integrand_alpha(alpha):
            if alpha >= 0.5 * math.pi - 1e-15:
                return 0.0
            r = a * math.tan(alpha)
            sec2 = 1.0 / (math.cos(alpha) ** 2)
            dp = rho * (m ** 2) * (r ** 2) / (8.0 * (math.pi ** 2) * ((r * r + a * a) ** 3))
            return 2.0 * math.pi * r * dp * a * sec2

        Fz_wall_quad = simpson(force_integrand_alpha, 0.0, 0.5 * math.pi, n=2000)
        Fz_exact = rho * (m ** 2) / (16.0 * math.pi * a * a)
        assert abs(Fz_wall_quad - Fz_exact) < 1e-12, f"Force mismatch: {Fz_wall_quad} vs {Fz_exact}"
        assert Fz_wall_quad > 0.0  # Always in +z direction (attractive toward source)

        # 5. Independent check via momentum balance on small sphere S_eps around the source
        # F_wall = - int_{S_eps} [(p - p_inf) n + rho u (u . n)] dS, with n = -e_R (outward from fluid)
        # So F_wall_z = + int_{S_eps} [(-0.5*rho*|u|^2) cos(theta) + rho * uz * (u . e_R)] dS
        def mom_integrand(theta):
            sin_t = math.sin(theta)
            cos_t = math.cos(theta)
            x = eps_s * sin_t
            z = a + eps_s * cos_t
            ux, _, uz = grad_phi_exact(x, 0.0, z, m, a)
            u2 = ux * ux + uz * uz
            u_dot_eR = ux * sin_t + uz * cos_t
            # Outward normal from fluid is n = -e_R, so -((p-p_inf)n_z + rho*uz*(u.n))
            # = (p - p_inf) cos(theta) + rho * uz * (u . e_R)
            # where p - p_inf = -0.5 * rho * u2
            return 2.0 * math.pi * (eps_s ** 2) * sin_t * (-0.5 * rho * u2 * cos_t + rho * uz * u_dot_eR)

        Fz_lagally_quad = simpson(mom_integrand, 0.0, math.pi, n=1000)
        assert abs(Fz_lagally_quad - Fz_exact) < 1e-6 * abs(Fz_exact), (
            f"Momentum-balance force mismatch: {Fz_lagally_quad} vs {Fz_exact}"
        )

    print("IB/2006/P1/q17A checks passed:")
    print("  - Laplace's equation nabla^2 phi = 0 verified in z > 0")
    print("  - Impermeability d(phi)/dz = 0 and wall velocity u_r = mr/(2*pi*(r^2+a^2)^(3/2)) verified")
    print("  - Volume flux through small source sphere and large hemisphere both equal m")
    print("  - Direct pressure integration gives F_z = +rho*m^2/(16*pi*a^2) (attractive)")
    print("  - Independent momentum-balance (Lagally) quadrature around source matches F_z")


if __name__ == "__main__":
    main()
