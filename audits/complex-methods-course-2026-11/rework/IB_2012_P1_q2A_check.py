#!/usr/bin/env python3
"""Independent verification script for IB/2012/P1/q2A (Complex Analysis / Complex Methods).

Standard library only (math, cmath).
Verifies:
1. Correct branch of log(z) with branch cut along theta = -pi/4 (arg in (-pi/4, 7pi/4)),
   smooth across theta = pi/2 and theta = pi inside D = {0 < arg z < 3pi/2}.
2. Bijectivity of zeta(z) = (2/(3*pi)) * log(z) between D and S = {0 < Im(zeta) < 1},
   with explicit inverse z(zeta) = exp((3*pi/2) * zeta).
3. Conformality (complex differentiability & Cauchy-Riemann equations) and zeta'(z) = 2/(3*pi*z) != 0.
4. Boundary correspondence: arg z = 0 -> Im(zeta) = 0; arg z = 3pi/2 -> Im(zeta) = 1.
5. Harmonicity (discrete 5-point Laplacian = 0 across all quadrants and axes in D),
   boundedness (|phi| <= |A|), and boundary limits of phi(z) = (2A/(3*pi)) * arg(z).
6. Confirmation that adding r^{2/3} sin(2*theta/3) yields an unbounded harmonic function
   with identical boundary values, showing why boundedness is needed for uniqueness.
"""

import cmath
import math


def arg_branch(z):
    """Continuous argument in (-pi/4, 7*pi/4), branch cut at theta = -pi/4 (fourth quadrant)."""
    th = math.atan2(z.imag, z.real)  # in (-pi, pi]
    if th <= -math.pi / 4.0:
        th += 2.0 * math.pi
    return th


def log_branch(z):
    return math.log(abs(z)) + 1j * arg_branch(z)


def zeta_map(z):
    return (2.0 / (3.0 * math.pi)) * log_branch(z)


def z_inv(zeta):
    return cmath.exp(1.5 * math.pi * zeta)


def phi_func(z, A):
    return (2.0 * A / (3.0 * math.pi)) * arg_branch(z)


def test_bijection_and_branch_continuity():
    # Test grid in D: r > 0, 0 < theta < 3*pi/2
    for r in [0.05, 0.5, 1.0, 2.7, 50.0]:
        for k in range(1, 30):
            th = (1.5 * math.pi) * k / 30.0
            z = r * cmath.exp(1j * th)
            zeta = zeta_map(z)
            assert 0.0 < zeta.imag < 1.0, f"Im(zeta) out of (0,1) for z={z}: {zeta}"
            z_back = z_inv(zeta)
            assert abs(z_back - z) < 1e-12 * max(1.0, abs(z)), f"Inverse failed: {z_back} vs {z}"

    # Test grid in strip S: u in R, 0 < v < 1
    for u in [-4.0, -1.0, 0.0, 1.5, 4.0]:
        for k in range(1, 20):
            v = k / 20.0
            zeta = complex(u, v)
            z = z_inv(zeta)
            th = arg_branch(z)
            assert 0.0 < th < 1.5 * math.pi, f"arg(z) out of (0, 3pi/2): {th}"
            zeta_back = zeta_map(z)
            assert abs(zeta_back - zeta) < 1e-12, f"Right inverse failed: {zeta_back} vs {zeta}"

    # Verify continuity right across the negative real axis (theta = pi) inside D
    eps = 1e-8
    z_above = complex(-2.0, eps)
    z_on = complex(-2.0, 0.0)
    z_below = complex(-2.0, -eps)
    assert abs(zeta_map(z_above) - zeta_map(z_on)) < 1e-7
    assert abs(zeta_map(z_below) - zeta_map(z_on)) < 1e-7
    # Confirm principal branch cmath.log WOULD jump here by 2*pi*i * (2/(3*pi)) = 4i/3
    principal_jump = abs((2.0 / (3.0 * math.pi)) * (cmath.log(z_above) - cmath.log(z_below)))
    assert abs(principal_jump - 4.0 / 3.0) < 1e-6

    print("[PASS] Conformal bijection D <-> S and branch continuity across negative real axis verified.")


def test_conformality_and_cauchy_riemann():
    h = 1e-7
    test_points = [
        complex(1.0, 1.0),    # Quadrant I
        complex(0.0, 2.0),    # Positive imaginary axis
        complex(-1.5, 0.8),   # Quadrant II
        complex(-3.0, 0.0),   # Negative real axis
        complex(-1.2, -1.7),  # Quadrant III
    ]
    for z in test_points:
        exact_deriv = 2.0 / (3.0 * math.pi * z)
        assert abs(exact_deriv) > 0.0
        for direction in [1.0, 1j, (1.0 + 1j) / math.sqrt(2.0)]:
            dh = h * direction
            num_deriv = (zeta_map(z + dh) - zeta_map(z - dh)) / (2.0 * dh)
            assert abs(num_deriv - exact_deriv) < 1e-9, f"Derivative mismatch at {z}: {num_deriv} vs {exact_deriv}"
        # Explicit Cauchy-Riemann check: u_x = v_y, u_y = -v_x
        u_x = (zeta_map(z + h).real - zeta_map(z - h).real) / (2.0 * h)
        v_x = (zeta_map(z + h).imag - zeta_map(z - h).imag) / (2.0 * h)
        u_y = (zeta_map(z + 1j * h).real - zeta_map(z - 1j * h).real) / (2.0 * h)
        v_y = (zeta_map(z + 1j * h).imag - zeta_map(z - 1j * h).imag) / (2.0 * h)
        assert abs(u_x - v_y) < 1e-9
        assert abs(u_y + v_x) < 1e-9
    print("[PASS] Complex derivative zeta'(z) = 2/(3*pi*z) and Cauchy-Riemann equations verified across D.")


def test_harmonic_function_and_bcs():
    h = 1e-4
    test_points = [
        complex(1.0, 0.5),    # Quadrant I
        complex(0.0, 1.5),    # Positive imaginary axis
        complex(-1.0, 1.0),   # Quadrant II
        complex(-2.5, 0.0),   # Negative real axis
        complex(-0.7, -1.8),  # Quadrant III
    ]
    for A in [-3.5, 0.0, 1.0, 4.2]:
        # Discrete 5-point Laplacian + exact circle mean-value property on all interior points
        for z in test_points:
            lap = (
                phi_func(z + h, A)
                + phi_func(z - h, A)
                + phi_func(z + 1j * h, A)
                + phi_func(z - 1j * h, A)
                - 4.0 * phi_func(z, A)
            ) / (h * h)
            assert abs(lap) < 5e-7, f"Laplacian nonzero at z={z}, A={A}: {lap}"

            # Mean-value property on a small circle inside D (exact for harmonic functions)
            rad = 0.2
            n_pts = 128
            avg = sum(phi_func(z + rad * cmath.exp(2j * math.pi * k / n_pts), A) for k in range(n_pts)) / n_pts
            assert abs(avg - phi_func(z, A)) < 1e-13, f"Mean-value property failed at z={z}, A={A}"

            # Check boundedness
            val = phi_func(z, A)
            assert abs(val) <= abs(A) + 1e-15

        # Boundary conditions: arg z -> 0+ gives 0; arg z -> (3*pi/2)- gives A
        eps = 1e-10
        for r in [0.1, 1.0, 10.0]:
            z0 = r * cmath.exp(1j * eps)
            z1 = r * cmath.exp(1j * (1.5 * math.pi - eps))
            assert abs(phi_func(z0, A) - 0.0) < 1e-9
            assert abs(phi_func(z1, A) - A) < 1e-9

    # Verify non-uniqueness without boundedness: extra mode r^{2/3} sin(2*theta/3)
    def mode(z):
        r = abs(z)
        th = arg_branch(z)
        return (r ** (2.0 / 3.0)) * math.sin((2.0 / 3.0) * th)

    for z in test_points:
        lap_m = (mode(z + h) + mode(z - h) + mode(z + 1j * h) + mode(z - 1j * h) - 4.0 * mode(z)) / (h * h)
        assert abs(lap_m) < 1e-6, f"Unbounded harmonic mode Laplacian failed at {z}: {lap_m}"
    # Vanishes on both boundaries theta = 0 and theta = 3*pi/2, but grows as r^{2/3} -> inf
    assert abs(mode(5.0 * cmath.exp(1j * 1e-12))) < 1e-9
    assert abs(mode(5.0 * cmath.exp(1j * (1.5 * math.pi - 1e-12)))) < 1e-9
    assert mode(1e6 * cmath.exp(1j * 0.75 * math.pi)) > 9999.0

    print("[PASS] Harmonicity, boundedness, boundary conditions, and unbounded-mode check all passed.")


if __name__ == "__main__":
    test_bijection_and_branch_continuity()
    test_conformality_and_cauchy_riemann()
    test_harmonic_function_and_bcs()
    print("ALL CHECKS PASSED FOR IB/2012/P1/q2A.")
