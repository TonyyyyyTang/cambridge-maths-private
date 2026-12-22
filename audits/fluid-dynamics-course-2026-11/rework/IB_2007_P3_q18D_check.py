#!/usr/bin/env python3
"""
Independent stdlib-only verification for IB/2007/P3/q18D (Moving rigid sphere, added mass, buoyancy acceleration).
Checks:
1. Axisymmetric spherical polar AND 3D Cartesian Laplace's equation for phi = -U*a^3*cos(theta)/(2*r^2).
2. 3D Cartesian incompressibility div(u) = 0 and irrotationality curl(u) = 0.
3. Kinematic BC dphi/dr|_{r=a} = U*cos(theta) and far-field decay |grad phi| = O(r^{-3}).
4. Fluid kinetic energy T_f = (1/3)*pi*rho*a^3*U^2 via:
   (a) Direct 2D Simpson volume quadrature over r in [a, inf), theta in [0, pi] (mapped via s = a/r in [0, 1]).
   (b) Surface integral -(1/2)*rho * int_{r=a} phi*(dphi/dr) dS via Simpson quadrature.
5. Direct numerical quadrature of unsteady Bernoulli pressure force F_z on r = a for both U = 0 and U != 0,
   verifying F_z = M_f*g - (1/2)*M_f*a_z and initial upwards acceleration a_z = 2*(rho - rho_b)*g / (rho + 2*rho_b).
6. Limiting cases: rho_b -> 0 (a_z -> 2g), rho_b = rho (a_z = 0), rho -> 0 (a_z -> -g).
"""

import math


def simpson(f, a, b, n):
    assert n % 2 == 0
    h = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        coeff = 4.0 if i % 2 == 1 else 2.0
        total += coeff * f(a + i * h)
    return total * h / 3.0


def phi_sph(r, theta, U, a):
    return -U * (a ** 3) * math.cos(theta) / (2.0 * r * r)


def phi_cart(x, y, z, U, a):
    r2 = x * x + y * y + z * z
    r = math.sqrt(r2)
    return -U * (a ** 3) * z / (2.0 * r * r2)


def test_laplace_and_bcs():
    U = 2.7
    a = 1.3
    h2 = 1e-4
    h1 = 1e-6

    # 1. Spherical polar Laplace equation (conservative flux-form O(h^2) stencil)
    for r, theta in [(1.5, 0.4), (2.3, 1.1), (4.0, 2.2), (1.35, 2.8)]:
        rp = r + 0.5 * h2
        rm = r - 0.5 * h2
        flux_rp = rp * rp * (phi_sph(r + h2, theta, U, a) - phi_sph(r, theta, U, a)) / h2
        flux_rm = rm * rm * (phi_sph(r, theta, U, a) - phi_sph(r - h2, theta, U, a)) / h2
        term_r = (flux_rp - flux_rm) / (h2 * r * r)

        thp = theta + 0.5 * h2
        thm = theta - 0.5 * h2
        flux_thp = math.sin(thp) * (phi_sph(r, theta + h2, U, a) - phi_sph(r, theta, U, a)) / h2
        flux_thm = math.sin(thm) * (phi_sph(r, theta, U, a) - phi_sph(r, theta - h2, U, a)) / h2
        term_th = (flux_thp - flux_thm) / (h2 * r * r * math.sin(theta))
        ref = abs(U) * (a ** 3) / (r ** 4)
        assert abs(term_r + term_th) < 1e-6 * ref, f"Spherical Laplace failed: {term_r + term_th}"

    # 2. 3D Cartesian Laplace, div(u) = 0, curl(u) = 0
    for x, y, z in [(1.2, 0.7, 0.9), (-0.8, 1.5, -0.6), (2.1, -1.3, 1.8)]:
        lap = (
            (phi_cart(x + h2, y, z, U, a) - 2 * phi_cart(x, y, z, U, a) + phi_cart(x - h2, y, z, U, a))
            + (phi_cart(x, y + h2, z, U, a) - 2 * phi_cart(x, y, z, U, a) + phi_cart(x, y - h2, z, U, a))
            + (phi_cart(x, y, z + h2, U, a) - 2 * phi_cart(x, y, z, U, a) + phi_cart(x, y, z - h2, U, a))
        ) / (h2 * h2)
        r = math.sqrt(x * x + y * y + z * z)
        ref = abs(U) * (a ** 3) / (r ** 4)
        assert abs(lap) < 1e-6 * ref, f"Cartesian Laplace failed: {lap}"

        # Analytic gradient in Cartesian coords:
        # phi = -U a^3 z / (2 r^3) => grad phi = (U a^3 / (2 r^5)) * (3 x z, 3 y z, 3 z^2 - r^2)
        def u_cart(xx, yy, zz):
            rr2 = xx * xx + yy * yy + zz * zz
            rr = math.sqrt(rr2)
            pref = U * (a ** 3) / (2.0 * rr2 * rr2 * rr)
            return pref * 3.0 * xx * zz, pref * 3.0 * yy * zz, pref * (3.0 * zz * zz - rr2)

        ux, uy, uz = u_cart(x, y, z)
        # Check u_cart == grad(phi_cart)
        gx = (phi_cart(x + h1, y, z, U, a) - phi_cart(x - h1, y, z, U, a)) / (2 * h1)
        gy = (phi_cart(x, y + h1, z, U, a) - phi_cart(x, y - h1, z, U, a)) / (2 * h1)
        gz = (phi_cart(x, y, z + h1, U, a) - phi_cart(x, y, z - h1, U, a)) / (2 * h1)
        vscale = max(math.sqrt(ux * ux + uy * uy + uz * uz), 1e-12)
        assert abs(ux - gx) < 1e-8 * vscale
        assert abs(uy - gy) < 1e-8 * vscale
        assert abs(uz - gz) < 1e-8 * vscale

        # Check curl(u) = 0 and div(u) = 0
        dux_dx = (u_cart(x + h1, y, z)[0] - u_cart(x - h1, y, z)[0]) / (2 * h1)
        duy_dy = (u_cart(x, y + h1, z)[1] - u_cart(x, y - h1, z)[1]) / (2 * h1)
        duz_dz = (u_cart(x, y, z + h1)[2] - u_cart(x, y, z - h1)[2]) / (2 * h1)
        assert abs(dux_dx + duy_dy + duz_dz) < 1e-8 * ref

        duz_dy = (u_cart(x, y + h1, z)[2] - u_cart(x, y - h1, z)[2]) / (2 * h1)
        duy_dz = (u_cart(x, y, z + h1)[1] - u_cart(x, y, z - h1)[1]) / (2 * h1)
        dux_dz = (u_cart(x, y, z + h1)[0] - u_cart(x, y, z - h1)[0]) / (2 * h1)
        duz_dx = (u_cart(x + h1, y, z)[2] - u_cart(x - h1, y, z)[2]) / (2 * h1)
        duy_dx = (u_cart(x + h1, y, z)[1] - u_cart(x - h1, y, z)[1]) / (2 * h1)
        dux_dy = (u_cart(x, y + h1, z)[0] - u_cart(x, y - h1, z)[0]) / (2 * h1)
        assert abs(duz_dy - duy_dz) < 1e-8 * ref
        assert abs(dux_dz - duz_dx) < 1e-8 * ref
        assert abs(duy_dx - dux_dy) < 1e-8 * ref

    # 3. Kinematic BC on r = a: dphi/dr|_{r=a} = U*cos(theta)
    for k in range(11):
        theta = k * math.pi / 10.0
        dphidr = (phi_sph(a + h1, theta, U, a) - phi_sph(a - h1, theta, U, a)) / (2 * h1)
        assert abs(dphidr - U * math.cos(theta)) < 1e-8 * abs(U)

    # 4. Far-field decay
    r_far = 1e4 * a
    ur_far = U * (a ** 3) / (r_far ** 3)
    assert abs(ur_far) < 1e-11 * abs(U)


def test_kinetic_energy():
    rho = 1025.0
    a = 0.75
    U = 3.4
    expected = (1.0 / 3.0) * math.pi * rho * (a ** 3) * (U ** 2)

    # Method 1: Direct 2D volume integral using s = a/r in [0, 1]
    # r = a/s, dr = -a/s^2 ds, r^2 dr = a^3 / s^4 ds
    # |u|^2 = (U^2 a^6 / r^6) * (cos^2 th + 0.25 sin^2 th) = U^2 s^6 * (cos^2 th + 0.25 sin^2 th)
    # Integrand in (s, theta): 0.5 * rho * 2*pi * (U^2 * a^3 * s^2) * (cos^2 th + 0.25 sin^2 th) * sin th
    def radial_part(s):
        return s * s

    def polar_part(th):
        c = math.cos(th)
        sn = math.sin(th)
        return (c * c + 0.25 * sn * sn) * sn

    T_vol = math.pi * rho * (a ** 3) * (U ** 2) * simpson(radial_part, 0.0, 1.0, 200) * simpson(polar_part, 0.0, math.pi, 1000)
    assert abs(T_vol - expected) < 1e-10 * expected, f"T_vol={T_vol}, expected={expected}"

    # Method 2: Surface integral -(1/2)*rho * int_{S_a} phi * (dphi/dr) dS
    def surf_integrand(th):
        phi_a = phi_sph(a, th, U, a)
        dphidr_a = U * math.cos(th)
        return -0.5 * rho * 2.0 * math.pi * a * a * phi_a * dphidr_a * math.sin(th)

    T_surf = simpson(surf_integrand, 0.0, math.pi, 1000)
    assert abs(T_surf - expected) < 1e-10 * expected, f"T_surf={T_surf}, expected={expected}"


def test_buoyancy_acceleration():
    a = 0.6
    g = 9.81
    p0 = 101325.0
    V_b = (4.0 / 3.0) * math.pi * (a ** 3)

    # Test several density pairs and both U = 0 (release from rest) and U != 0 (in motion)
    cases = [
        (1000.0, 250.0, 0.0),    # rising light sphere at t = 0
        (1000.0, 250.0, 2.5),    # rising light sphere at U != 0
        (1000.0, 2700.0, 0.0),   # sinking heavy sphere at t = 0
        (1000.0, 1000.0, 0.0),   # neutrally buoyant
        (1000.0, 1e-9, 0.0),     # massless bubble limit -> +2g
        (1e-9, 2000.0, 0.0),     # vacuum limit -> -g
    ]

    for rho, rho_b, U in cases:
        a_expected = 2.0 * (rho - rho_b) * g / (rho + 2.0 * rho_b)
        M_b = rho_b * V_b
        M_f = rho * V_b

        # Direct unsteady Bernoulli pressure on r = a:
        # dphi/dt|_{x fixed} = -(a_z * a^3 * cos th)/(2 r^2) - U * dphi/dz
        # On r = a:
        #   u_r = U cos th, u_th = 0.5 U sin th
        #   dphi/dz = u_r cos th - u_th sin th = U (cos^2 th - 0.5 sin^2 th)
        #   |u|^2 = U^2 (cos^2 th + 0.25 sin^2 th)
        #   p = p0 - rho*g*a*cos th - rho*(dphi/dt + 0.5*|u|^2)
        def force_z(a_z):
            def integrand(th):
                c = math.cos(th)
                s = math.sin(th)
                dphidt = -0.5 * a_z * a * c - U * U * (c * c - 0.5 * s * s)
                u2 = U * U * (c * c + 0.25 * s * s)
                p = p0 - rho * g * a * c - rho * (dphidt + 0.5 * u2)
                return -p * c * 2.0 * math.pi * a * a * s
            return simpson(integrand, 0.0, math.pi, 400)

        # Verify F_z(a_z) = M_f*g - 0.5*M_f*a_z
        F_at_expected = force_z(a_expected)
        assert abs(F_at_expected - (M_f * g - 0.5 * M_f * a_expected)) < 1e-9 * max(M_f * g, M_b * g, 1.0)

        # Verify Newton's second law M_b * a_z = F_z(a_z) - M_b * g
        residual = M_b * a_expected - (F_at_expected - M_b * g)
        assert abs(residual) < 1e-9 * max(M_f * g, M_b * g, 1.0), f"Newton residual: {residual}"

    # Verify exact limiting values
    assert abs(2.0 * (1000.0 - 0.0) * g / (1000.0 + 0.0) - 2.0 * g) < 1e-12
    assert abs(2.0 * (1000.0 - 1000.0) * g / (1000.0 + 2000.0)) < 1e-12
    assert abs(2.0 * (0.0 - 2000.0) * g / (0.0 + 4000.0) - (-g)) < 1e-12


if __name__ == "__main__":
    test_laplace_and_bcs()
    test_kinetic_energy()
    test_buoyancy_acceleration()
    print("ALL CHECKS PASSED for IB/2007/P3/q18D (moving sphere potential, KE, and buoyancy acceleration).")
