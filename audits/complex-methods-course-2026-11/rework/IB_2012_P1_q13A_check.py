"""Independent verification for IB/2012/P1/q13A (Complex Analysis / Complex Methods)."""

import cmath
import math


def periodic_trapezoidal(func, n=512):
    """Composite trapezoidal rule on [0, 2*pi] (spectrally accurate for smooth 2*pi-periodic integrands)."""
    dtheta = 2.0 * math.pi / n
    total = 0j
    for k in range(n):
        total += func(k * dtheta)
    return total * dtheta


def test_algebraic_kernel_identities():
    """Verify the algebraic identities on the unit circle zeta = e^{i*theta}."""
    for r in [0.0, 0.25, 0.65, 0.9]:
        for alpha in [0.0, 0.7, -1.9, 2.8]:
            z = r * cmath.exp(1j * alpha)
            for theta in [0.0, 0.4, 1.8, 4.1, 5.9]:
                zeta = cmath.exp(1j * theta)
                denom = 1.0 - 2.0 * r * math.cos(alpha - theta) + r * r
                assert abs(abs(zeta - z) ** 2 - denom) < 1e-14

                if r > 0.0:
                    z_inv = 1.0 / z.conjugate()
                    # Hint identity: zeta / (zeta - 1/conj(z)) == -conj(z) / (conj(zeta) - conj(z))
                    lhs_hint = zeta / (zeta - z_inv)
                    rhs_hint = -z.conjugate() / (zeta.conjugate() - z.conjugate())
                    assert abs(lhs_hint - rhs_hint) < 1e-13

                    # Poisson kernel from difference of Cauchy kernels
                    diff_kernel = zeta / (zeta - z) - zeta / (zeta - z_inv)
                    poisson_kernel = (1.0 - abs(z) ** 2) / (abs(zeta - z) ** 2)
                    assert abs(diff_kernel - poisson_kernel) < 1e-13

                # Schwarz kernel identity: (1 - r^2 + 2ir sin(alpha - theta)) / denom == (zeta + z) / (zeta - z)
                lhs_schwarz = (1.0 - r * r + 2j * r * math.sin(alpha - theta)) / denom
                rhs_schwarz = (zeta + z) / (zeta - z)
                assert abs(lhs_schwarz - rhs_schwarz) < 1e-13

    print("PASS: All algebraic kernel identities (hint, Poisson, Schwarz) verified to < 1e-13")


def test_integral_representations():
    """Verify Cauchy, reflected zero integral, Poisson (f and u), conjugate Poisson (v), and Schwarz formulas."""
    test_functions = [
        ("exp(1.2z) + 0.5iz", lambda z: cmath.exp(1.2 * z) + 0.5j * z),
        ("1/(z - 2.3 + 0.7i)", lambda z: 1.0 / (z - 2.3 + 0.7j)),
        ("sin(z + 0.4i) + 3i", lambda z: cmath.sin(z + 0.4j) + 3j),
        ("log(2 + z)", lambda z: cmath.log(2.0 + z)),
    ]

    test_points = [
        (0.0, 0.0),
        (0.3, 0.5),
        (0.6, -1.2),
        (0.8, 2.4),
    ]

    for name, f in test_functions:
        v0 = f(0.0 + 0.0j).imag
        for r, alpha in test_points:
            z = r * cmath.exp(1j * alpha)
            fz = f(z)
            uz = fz.real
            vz = fz.imag

            # 1. Cauchy integral formula around unit circle
            cauchy_val = periodic_trapezoidal(
                lambda th, z=z, f=f: f(cmath.exp(1j * th)) * cmath.exp(1j * th) / (cmath.exp(1j * th) - z)
            ) / (2.0 * math.pi)
            assert abs(cauchy_val - fz) < 1e-12, f"Cauchy failed for {name} at z={z}"

            # 2. Vanishing integral at 1/conj(z) for z != 0
            if r > 0.0:
                z_inv = 1.0 / z.conjugate()
                zero_val = periodic_trapezoidal(
                    lambda th, zi=z_inv, f=f: f(cmath.exp(1j * th)) * cmath.exp(1j * th) / (cmath.exp(1j * th) - zi)
                ) / (2.0 * math.pi)
                assert abs(zero_val) < 1e-12, f"Vanishing integral at 1/conj(z) failed for {name} at z={z}"

            # 3. Poisson integral formula for holomorphic f(z)
            poisson_f = periodic_trapezoidal(
                lambda th, z=z, f=f: f(cmath.exp(1j * th)) * (1.0 - abs(z) ** 2) / (abs(cmath.exp(1j * th) - z) ** 2)
            ) / (2.0 * math.pi)
            assert abs(poisson_f - fz) < 1e-12, f"Poisson f failed for {name} at z={z}"

            # 4. Poisson integral formula for harmonic u(r, alpha)
            poisson_u = periodic_trapezoidal(
                lambda th, r=r, alpha=alpha, f=f: f(cmath.exp(1j * th)).real
                * (1.0 - r * r)
                / (1.0 - 2.0 * r * math.cos(alpha - th) + r * r)
            ) / (2.0 * math.pi)
            assert abs(poisson_u.real - uz) < 1e-12, f"Poisson u failed for {name} at z={z}"

            # 5. Conjugate Poisson formula for harmonic conjugate v(r, alpha)
            conj_poisson_v = v0 + periodic_trapezoidal(
                lambda th, r=r, alpha=alpha, f=f: f(cmath.exp(1j * th)).real
                * (r * math.sin(alpha - th))
                / (1.0 - 2.0 * r * math.cos(alpha - th) + r * r)
            ).real / math.pi
            assert abs(conj_poisson_v - vz) < 1e-12, f"Conjugate Poisson v failed for {name} at z={z}"

            # 6. Schwarz integral formula for f(z)
            schwarz_f = 1j * v0 + periodic_trapezoidal(
                lambda th, z=z, f=f: f(cmath.exp(1j * th)).real
                * (cmath.exp(1j * th) + z)
                / (cmath.exp(1j * th) - z)
            ) / (2.0 * math.pi)
            assert abs(schwarz_f - fz) < 1e-12, f"Schwarz formula failed for {name} at z={z}"

            # 7. Check u is harmonic via discrete 5-point Laplacian
            h = 1e-4
            lap_u = (
                f(z + h).real + f(z - h).real + f(z + 1j * h).real + f(z - 1j * h).real - 4.0 * uz
            ) / (h * h)
            assert abs(lap_u) < 1e-5, f"Laplacian check failed for {name} at z={z}: {lap_u}"

    print("PASS: Cauchy, vanishing 1/conj(z), Poisson (f & u), conjugate Poisson (v), and Schwarz formulas verified (< 1e-12)")


if __name__ == "__main__":
    test_algebraic_kernel_identities()
    test_integral_representations()
    print("ALL CHECKS PASSED")
