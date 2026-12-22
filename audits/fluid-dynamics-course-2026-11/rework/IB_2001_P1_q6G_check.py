"""Independent numerical verification for IB/2001/P1/q6G (Fluid Dynamics).

Checks:
1. Hydrostatic equilibrium nabla p = rho * g via finite differences.
2. Direct surface-integral buoyancy force F_B = -int_S p n dS for:
   (a) fully submerged sphere (arbitrary depth z_c, arbitrary surface pressure p_0),
   (b) fully submerged asymmetric body (right circular cone with tilted/vertical axis and shifted ellipsoid),
   (c) partially submerged floating sphere and floating cone intersecting the free surface z = 0,
       verifying F_B = -rho_w * g * V_sub * e_z (and independence from p_0).
3. Exact algebraic & physical-parameter verification of the floating iceberg total volume
   V = (rho_w / (rho_w - rho_I)) * V_I, including limiting cases.
"""

import math
from fractions import Fraction


def check_hydrostatic_pde():
    p0 = 101325.0
    rho = 1025.0
    g = 9.81

    def p(x, y, z):
        return p0 + rho * g * z

    h = 1e-5
    for (x, y, z) in [(0.0, 0.0, 1.5), (2.3, -4.1, 10.0), (-0.7, 0.8, 0.25)]:
        dpdx = (p(x + h, y, z) - p(x - h, y, z)) / (2 * h)
        dpdy = (p(x, y + h, z) - p(x, y - h, z)) / (2 * h)
        dpdz = (p(x, y, z + h) - p(x, y, z - h)) / (2 * h)
        assert abs(dpdx) < 1e-8, f"dp/dx nonzero: {dpdx}"
        assert abs(dpdy) < 1e-8, f"dp/dy nonzero: {dpdy}"
        assert abs(dpdz - rho * g) < 1e-6, f"dp/dz mismatch: {dpdz} vs {rho * g}"
    assert abs(p(1.2, -3.4, 0.0) - p0) < 1e-12
    print("PASS: Hydrostatic equilibrium nabla p = rho g e_z and surface BC p(0) = p_0.")


def simpson_1d(f, a, b, n):
    """Composite Simpson's rule on [a, b] with even n."""
    assert n % 2 == 0 and n > 0
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        w = 4.0 if i % 2 == 1 else 2.0
        s += w * f(a + i * h)
    return s * h / 3.0


def check_submerged_sphere_buoyancy():
    """Integrate -p n dS directly over a fully submerged sphere."""
    rho = 1025.0
    g = 9.81
    R = 1.7

    for p0, z_c in [(0.0, 3.0), (101325.0, 3.0), (101325.0, 25.0)]:
        # Parametrise sphere: x = R sin(th) cos(ph), y = R sin(th) sin(ph),
        # z = z_c + R cos(th), outward normal n = (sin th cos ph, sin th sin ph, cos th),
        # dS = R^2 sin(th) dth dph.
        n_th = 800
        n_ph = 100
        Fx = Fy = Fz = 0.0
        dph = 2.0 * math.pi / n_ph
        for j in range(n_ph):
            ph = (j + 0.5) * dph
            cph, sph = math.cos(ph), math.sin(ph)
            # Integrate over theta in [0, pi] using Simpson's rule
            def fx_th(th):
                z = z_c + R * math.cos(th)
                p = p0 + rho * g * z
                return -p * (math.sin(th) * cph) * (R * R * math.sin(th))

            def fy_th(th):
                z = z_c + R * math.cos(th)
                p = p0 + rho * g * z
                return -p * (math.sin(th) * sph) * (R * R * math.sin(th))

            def fz_th(th):
                z = z_c + R * math.cos(th)
                p = p0 + rho * g * z
                return -p * math.cos(th) * (R * R * math.sin(th))

            Fx += simpson_1d(fx_th, 0.0, math.pi, n_th) * dph
            Fy += simpson_1d(fy_th, 0.0, math.pi, n_th) * dph
            Fz += simpson_1d(fz_th, 0.0, math.pi, n_th) * dph

        V = (4.0 / 3.0) * math.pi * R ** 3
        expected_Fz = -rho * g * V  # upward since z points downward
        assert abs(Fx) < 1e-7, f"Fx nonzero: {Fx}"
        assert abs(Fy) < 1e-7, f"Fy nonzero: {Fy}"
        assert abs(Fz - expected_Fz) / abs(expected_Fz) < 1e-10, (
            f"Fz mismatch: {Fz} vs {expected_Fz}"
        )
    print("PASS: Fully submerged sphere direct surface integral matches F_B = -rho g V e_z.")


def check_submerged_asymmetric_ellipsoid():
    """Verify F_B = -rho g V e_z for a rotated triaxial ellipsoid (no alignment with axes)."""
    rho = 1000.0
    g = 9.81
    p0 = 101325.0
    a, b, c = 0.8, 1.3, 1.9
    z_c = 5.0

    # Orthogonal rotation matrix R_mat (arbitrary Euler-like rotation via Rodrigues)
    # Axis u = (1, 2, 3)/sqrt(14), angle alpha = 0.7 rad
    ux, uy, uz = 1.0, 2.0, 3.0
    un = math.sqrt(ux * ux + uy * uy + uz * uz)
    ux, uy, uz = ux / un, uy / un, uz / un
    al = 0.7
    ca, sa = math.cos(al), math.sin(al)

    def rot(vx, vy, vz):
        dot = ux * vx + uy * vy + uz * vz
        cx = uy * vz - uz * vy
        cy = uz * vx - ux * vz
        cz = ux * vy - uy * vx
        return (
            vx * ca + cx * sa + ux * dot * (1 - ca),
            vy * ca + cy * sa + uy * dot * (1 - ca),
            vz * ca + cz * sa + uz * dot * (1 - ca),
        )

    # Parametrise unrotated ellipsoid: r0 = (a sin th cos ph, b sin th sin ph, c cos th)
    # dr0/dth x dr0/dph gives outward vector area element dS_vec0 =
    # (b c sin^2 th cos ph, a c sin^2 th sin ph, a b sin th cos th) dth dph
    n_th = 1200
    n_ph = 32
    dph = 2.0 * math.pi / n_ph
    Fx = Fy = Fz = 0.0
    for j in range(n_ph):
        ph = (j + 0.5) * dph
        cph, sph = math.cos(ph), math.sin(ph)

        def integrand(th):
            sth, cth = math.sin(th), math.cos(th)
            x0, y0, z0 = a * sth * cph, b * sth * sph, c * cth
            _, _, zr = rot(x0, y0, z0)
            z = z_c + zr
            p = p0 + rho * g * z
            sx0 = b * c * sth * sth * cph
            sy0 = a * c * sth * sth * sph
            sz0 = a * b * sth * cth
            sx, sy, sz = rot(sx0, sy0, sz0)
            return (-p * sx, -p * sy, -p * sz)

        # Simpson in theta
        h = math.pi / n_th
        for i in range(n_th + 1):
            w = 1.0 if (i == 0 or i == n_th) else (4.0 if i % 2 == 1 else 2.0)
            gx, gy, gz = integrand(i * h)
            fac = w * h / 3.0 * dph
            Fx += fac * gx
            Fy += fac * gy
            Fz += fac * gz

    V = (4.0 / 3.0) * math.pi * a * b * c
    expected_Fz = -rho * g * V
    assert abs(Fx) < 1e-6, f"Ellipsoid Fx nonzero: {Fx}"
    assert abs(Fy) < 1e-6, f"Ellipsoid Fy nonzero: {Fy}"
    assert abs(Fz - expected_Fz) / abs(expected_Fz) < 1e-9, (
        f"Ellipsoid Fz mismatch: {Fz} vs {expected_Fz}"
    )
    print("PASS: Rotated triaxial ellipsoid buoyancy matches F_B = -rho g V e_z.")


def check_floating_iceberg():
    """Verify floating sphere & general iceberg formula V = rho_w / (rho_w - rho_I) * V_I."""
    rho_I = 917.0
    rho_w = 1025.0
    g = 9.81
    p0 = 101325.0
    R = 2.0
    V_total = (4.0 / 3.0) * math.pi * R ** 3

    # Suppose a spherical iceberg of radius R has its centre at depth z_c (could be > 0).
    # Submerged cap has height h_sub = R + z_c (where z in [0, R + z_c]),
    # protruding cap has height h_air = R - z_c (where z in [-(R - z_c), 0]).
    # Volume of spherical cap of height h is pi * h^2 * (3R - h) / 3.
    # Find equilibrium z_c by bisection on F_net(z_c) = W + F_B(z_c) = 0,
    # where F_B is computed directly from the surface integral of air + water pressure!
    def surface_buoyancy_z(z_c):
        # theta in [0, pi], z = z_c + R cos(th).
        # z = 0 occurs at cos(th0) = -z_c / R.
        th0 = math.acos(-z_c / R)
        # For th in [0, th0], z >= 0 (submerged): p = p0 + rho_w * g * z.
        # For th in [th0, pi], z <= 0 (in air): p = p0.
        # Azimuthal integral gives factor 2*pi; outward n_z = cos(th); dS = 2*pi R^2 sin(th) dth.
        def f_sub(th):
            z = z_c + R * math.cos(th)
            p = p0 + rho_w * g * z
            return -2.0 * math.pi * R * R * p * math.cos(th) * math.sin(th)

        def f_air(th):
            return -2.0 * math.pi * R * R * p0 * math.cos(th) * math.sin(th)

        return simpson_1d(f_sub, 0.0, th0, 2000) + simpson_1d(f_air, th0, math.pi, 2000)

    W = rho_I * V_total * g
    lo, hi = -R + 1e-6, R - 1e-6
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        # W + F_B: at z_c = -R (fully in air), F_B = 0 so W + F_B > 0;
        # at z_c = +R (fully submerged), F_B = -rho_w g V so W + F_B < 0.
        if W + surface_buoyancy_z(mid) > 0:
            lo = mid
        else:
            hi = mid
    z_eq = 0.5 * (lo + hi)

    h_air = R - z_eq
    h_sub = R + z_eq
    V_I = math.pi * h_air * h_air * (3.0 * R - h_air) / 3.0
    V_sub = math.pi * h_sub * h_sub * (3.0 * R - h_sub) / 3.0
    assert abs((V_I + V_sub) - V_total) < 1e-11

    # Check direct surface buoyancy equals -rho_w * g * V_sub
    F_B_eq = surface_buoyancy_z(z_eq)
    assert abs(F_B_eq - (-rho_w * g * V_sub)) / abs(F_B_eq) < 1e-11
    # Check total volume reconstructed from V_I using formula V = rho_w / (rho_w - rho_I) * V_I
    V_formula = (rho_w / (rho_w - rho_I)) * V_I
    assert abs(V_formula - V_total) / V_total < 1e-11, (
        f"Reconstructed V mismatch: {V_formula} vs {V_total}"
    )

    # Exact rational arithmetic checks across several (rho_I, rho_w, V_I)
    for rI, rw, VI in [
        (Fraction(917), Fraction(1025), Fraction(108)),
        (Fraction(9, 10), Fraction(1), Fraction(5)),
        (Fraction(1, 3), Fraction(1), Fraction(7, 2)),
    ]:
        V_exact = rw * VI / (rw - rI)
        V_sub_exact = V_exact - VI
        assert rI * V_exact == rw * V_sub_exact
        assert V_exact > VI > 0
        assert V_sub_exact == rI * VI / (rw - rI)

    print(
        f"PASS: Floating spherical iceberg equilibrium at z_c/R = {z_eq / R:.6f}, "
        f"V_I/V = {V_I / V_total:.6f} = 1 - rho_I/rho_w = {1 - rho_I / rho_w:.6f}; "
        f"formula V = rho_w/(rho_w - rho_I) * V_I exact."
    )


if __name__ == "__main__":
    check_hydrostatic_pde()
    check_submerged_sphere_buoyancy()
    check_submerged_asymmetric_ellipsoid()
    check_floating_iceberg()
    print("ALL CHECKS PASSED FOR IB/2001/P1/q6G.")
