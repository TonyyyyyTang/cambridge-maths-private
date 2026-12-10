"""Independent verification for IB/2008/P1/q3C (Complex Analysis / Complex Methods)."""

import cmath
import math


def signed_angle(v1, v2):
    """Signed angle in (-pi, pi] from non-zero complex tangent vector v1 to v2."""
    return cmath.phase(v2 / v1)


def numerical_derivative(gamma, t=0.0, h=1e-4):
    """4th-order central difference approximation to gamma'(t)."""
    return (-gamma(t + 2 * h) + 8 * gamma(t + h) - 8 * gamma(t - h) + gamma(t - 2 * h)) / (12 * h)


def numerical_jacobian(f, z0, h=1e-4):
    """4th-order central difference partial derivatives u_x, u_y, v_x, v_y at z0."""
    df_dx = (-f(z0 + 2 * h) + 8 * f(z0 + h) - 8 * f(z0 - h) + f(z0 - 2 * h)) / (12 * h)
    df_dy = (-f(z0 + 2j * h) + 8 * f(z0 + 1j * h) - 8 * f(z0 - 1j * h) + f(z0 - 2j * h)) / (12 * h)
    ux, vx = df_dx.real, df_dx.imag
    uy, vy = df_dy.real, df_dy.imag
    return ux, uy, vx, vy


def test_analytic_functions():
    """Verify conformality (a) and Jacobian = |f'(z)|^2 (b) on concrete analytic maps."""
    test_maps = [
        ("exp(z)", cmath.exp, cmath.exp, [0.3 - 0.7j, -1.2 + 2.1j]),
        ("z^3 + 2iz", lambda z: z**3 + 2j * z, lambda z: 3 * z**2 + 2j, [0.5 + 0.4j, -0.8 + 1.1j]),
        ("sin(z)", cmath.sin, cmath.cos, [0.2 + 0.9j, 1.0 - 0.5j]),
        ("(z+1)/(z-2i)", lambda z: (z + 1) / (z - 2j), lambda z: (-2j - 1) / (z - 2j) ** 2, [1.1 + 0.3j, -0.6 - 0.8j]),
    ]

    for name, f, fp, points in test_maps:
        for z0 in points:
            fp0 = fp(z0)
            assert abs(fp0) > 1e-3

            # Two non-trivial smooth curved paths intersecting at z0 at t = 0
            gamma1 = lambda t, z0=z0: z0 + (1.2 + 0.5j) * t + (0.3 - 0.7j) * t**2 + 0.2j * t**3
            gamma2 = lambda t, z0=z0: z0 + (-0.4 + 1.1j) * t + (0.6 + 0.2j) * t**2 - 0.3 * t**3

            Gamma1 = lambda t, f=f, g=gamma1: f(g(t))
            Gamma2 = lambda t, f=f, g=gamma2: f(g(t))

            v1 = numerical_derivative(gamma1)
            v2 = numerical_derivative(gamma2)
            w1 = numerical_derivative(Gamma1)
            w2 = numerical_derivative(Gamma2)

            # Check chain rule Gamma_k'(0) = f'(z0) * gamma_k'(0)
            assert abs(w1 - fp0 * v1) < 1e-10, f"Chain rule failed for {name}"
            assert abs(w2 - fp0 * v2) < 1e-10, f"Chain rule failed for {name}"

            # Check signed angle preservation (both magnitude and orientation)
            ang_z = signed_angle(v1, v2)
            ang_w = signed_angle(w1, w2)
            angle_diff = abs((ang_w - ang_z + math.pi) % (2 * math.pi) - math.pi)
            assert angle_diff < 1e-10, f"Angle not preserved for {name} at {z0}: diff={angle_diff}"

            # Check Cauchy-Riemann equations and Jacobian = |f'(z0)|^2
            ux, uy, vx, vy = numerical_jacobian(f, z0)
            assert abs(ux - vy) < 1e-10, f"CR1 failed for {name}"
            assert abs(uy + vx) < 1e-10, f"CR2 failed for {name}"
            jac = ux * vy - uy * vx
            expected_jac = abs(fp0) ** 2
            assert abs(jac - expected_jac) < 1e-10, f"Jacobian mismatch for {name}: {jac} vs {expected_jac}"

            # Check infinitesimal area scaling on a small square of side delta
            delta = 1e-4
            p00 = f(z0)
            p10 = f(z0 + delta)
            p01 = f(z0 + 1j * delta)
            # Signed parallelogram area = Im(conj(p10 - p00) * (p01 - p00))
            a1 = p10 - p00
            a2 = p01 - p00
            signed_area = a1.real * a2.imag - a1.imag * a2.real
            ratio = signed_area / (delta * delta)
            assert abs(ratio - expected_jac) < 1e-3, f"Area scaling failed for {name}: {ratio} vs {expected_jac}"

    print("PASS: Conformality (angle & orientation preservation) and Jacobian = |f'(z)|^2 verified on all analytic maps")


def test_edge_cases():
    """Verify critical point f'(z0)=0 (angle doubling, Jacobian 0) and non-analytic f(z)=conj(z)."""
    # Critical point of f(z) = z^2 at z0 = 0
    f_sq = lambda z: z * z
    ux, uy, vx, vy = numerical_jacobian(f_sq, 0.0 + 0.0j)
    jac0 = ux * vy - uy * vx
    assert abs(jac0 - 0.0) < 1e-12
    # Rays at angles 0 and pi/6 map to rays at angles 0 and pi/3 (angle doubled, not preserved)
    r = 1e-3
    ang_before = cmath.phase(cmath.exp(1j * math.pi / 6) / 1.0)
    ang_after = cmath.phase(f_sq(r * cmath.exp(1j * math.pi / 6)) / f_sq(r))
    assert abs(ang_after - 2 * ang_before) < 1e-12

    # Non-analytic f(z) = conj(z): reverses orientation, Jacobian = -1 != +1
    f_conj = lambda z: z.conjugate()
    ux, uy, vx, vy = numerical_jacobian(f_conj, 0.5 + 0.3j)
    jac_conj = ux * vy - uy * vx
    assert abs(jac_conj - (-1.0)) < 1e-12

    print("PASS: Edge cases verified (critical point z^2 doubles angles with J=0; non-analytic conj(z) has J=-1)")


if __name__ == "__main__":
    test_analytic_functions()
    test_edge_cases()
    print("ALL CHECKS PASSED")
