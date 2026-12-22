#!/usr/bin/env python3
"""Independent verification script for IB/2015/P3/q18B (Fluid Dynamics).
Standard library only.
"""
import math


def phi_forced(x, z, t, k, omega, p0, rho, g):
    ak = abs(k)
    return (omega * p0) / (rho * (omega**2 - g * ak)) * math.exp(ak * z) * math.sin(k * x - omega * t)


def h_forced(x, t, k, omega, p0, rho, g):
    ak = abs(k)
    return (ak * p0) / (rho * (omega**2 - g * ak)) * math.cos(k * x - omega * t)


def phi_resonant(x, z, t, k, omega, p0, rho):
    # Valid for k > 0, omega^2 = g * k, omega != 0
    return (p0 / (2.0 * rho)) * math.exp(k * z) * (
        -t * math.cos(k * x - omega * t) + (1.0 / omega) * math.sin(k * x - omega * t)
    )


def h_resonant(x, t, k, omega, p0, rho):
    return (k * p0 / (2.0 * rho * omega)) * t * math.sin(k * x - omega * t)


def test_nonresonant_pde_and_bcs():
    eps = 1e-5
    params_list = [
        # (k, omega, p0, rho, g)
        (1.7, 2.3, 12.0, 1000.0, 9.81),     # k > 0, omega^2 < g k
        (1.7, 6.5, 12.0, 1000.0, 9.81),     # k > 0, omega^2 > g k
        (-2.1, 3.0, 8.5, 1025.0, 9.81),     # k < 0, omega^2 < g |k|
        (-2.1, 7.2, 8.5, 1025.0, 9.81),     # k < 0, omega^2 > g |k|
        (0.9, -4.1, 5.0, 1000.0, 9.81),     # omega < 0
    ]
    pts_bulk = [(-1.2, -0.5, 0.3), (0.7, -2.0, 1.4), (2.3, -0.1, -0.8)]
    pts_surf = [(-1.5, 0.2), (0.0, 0.0), (1.1, 2.7), (3.4, -0.9)]

    max_lap_err = 0.0
    max_kbc_err = 0.0
    max_dbc_err = 0.0
    max_comb_err = 0.0

    for (k, omega, p0, rho, g) in params_list:
        for (x, z, t) in pts_bulk:
            phi_xx = (
                phi_forced(x + eps, z, t, k, omega, p0, rho, g)
                - 2.0 * phi_forced(x, z, t, k, omega, p0, rho, g)
                + phi_forced(x - eps, z, t, k, omega, p0, rho, g)
            ) / (eps**2)
            phi_zz = (
                phi_forced(x, z + eps, t, k, omega, p0, rho, g)
                - 2.0 * phi_forced(x, z, t, k, omega, p0, rho, g)
                + phi_forced(x, z - eps, t, k, omega, p0, rho, g)
            ) / (eps**2)
            max_lap_err = max(max_lap_err, abs(phi_xx + phi_zz))

        # Check decay as z -> -infinity
        deep_val = abs(phi_forced(0.5, -50.0, 0.7, k, omega, p0, rho, g))
        assert deep_val < 1e-18, f"Decay failed: {deep_val}"

        for (x, t) in pts_surf:
            h_t = (h_forced(x, t + eps, k, omega, p0, rho, g) - h_forced(x, t - eps, k, omega, p0, rho, g)) / (2.0 * eps)
            # One-sided second-order derivative for phi_z at z=0 from z <= 0
            phi_z = (
                3.0 * phi_forced(x, 0.0, t, k, omega, p0, rho, g)
                - 4.0 * phi_forced(x, -eps, t, k, omega, p0, rho, g)
                + phi_forced(x, -2.0 * eps, t, k, omega, p0, rho, g)
            ) / (2.0 * eps)
            max_kbc_err = max(max_kbc_err, abs(h_t - phi_z))

            phi_t = (
                phi_forced(x, 0.0, t + eps, k, omega, p0, rho, g)
                - phi_forced(x, 0.0, t - eps, k, omega, p0, rho, g)
            ) / (2.0 * eps)
            dbc_res = phi_t + g * h_forced(x, t, k, omega, p0, rho, g) + (p0 / rho) * math.cos(k * x - omega * t)
            max_dbc_err = max(max_dbc_err, abs(dbc_res))

            phi_tt = (
                phi_forced(x, 0.0, t + eps, k, omega, p0, rho, g)
                - 2.0 * phi_forced(x, 0.0, t, k, omega, p0, rho, g)
                + phi_forced(x, 0.0, t - eps, k, omega, p0, rho, g)
            ) / (eps**2)
            comb_res = phi_tt + g * phi_z + (p0 * omega / rho) * math.sin(k * x - omega * t)
            max_comb_err = max(max_comb_err, abs(comb_res))

    print(f"Non-resonant max Laplace residual:  {max_lap_err:.3e}")
    print(f"Non-resonant max KBC residual:      {max_kbc_err:.3e}")
    print(f"Non-resonant max DBC residual:      {max_dbc_err:.3e}")
    print(f"Non-resonant max combined residual: {max_comb_err:.3e}")
    assert max_lap_err < 1e-7
    assert max_kbc_err < 1e-8
    assert max_dbc_err < 1e-8
    assert max_comb_err < 1e-6


def test_limiting_cases():
    p0, rho, g = 15.0, 1000.0, 9.81
    k, x, z, t = 1.4, 0.8, -0.5, 1.2
    # Hydrostatic limit omega -> 0
    h_stat = h_forced(x, t, k, 0.0, p0, rho, g)
    h_expected = -(p0 / (rho * g)) * math.cos(k * x)
    phi_stat = phi_forced(x, z, t, k, 0.0, p0, rho, g)
    assert abs(h_stat - h_expected) < 1e-15
    assert abs(phi_stat) < 1e-15

    # k -> 0 limit with omega != 0
    omega = 3.5
    k_small = 1e-9
    phi_k0 = phi_forced(x, z, t, k_small, omega, p0, rho, g)
    phi_k0_expected = -(p0 / (rho * omega)) * math.sin(omega * t)
    h_k0 = h_forced(x, t, k_small, omega, p0, rho, g)
    assert abs(phi_k0 - phi_k0_expected) < 1e-8
    assert abs(h_k0) < 1e-10
    print("Limiting cases (omega=0 hydrostatic & k->0 spatially uniform): PASSED")


def test_resonant_solution():
    eps1 = 1e-6
    eps2 = 1e-4
    p0, rho, g = 10.0, 1000.0, 9.81
    max_res_lap = 0.0
    max_res_kbc = 0.0
    max_res_dbc = 0.0
    for k, sgn in [(1.5, 1.0), (1.5, -1.0), (0.4, 1.0)]:
        omega = sgn * math.sqrt(g * k)
        for (x, z, t) in [(0.3, -0.7, 2.5), (-1.1, -0.2, 4.0)]:
            phi_xx = (
                phi_resonant(x + eps2, z, t, k, omega, p0, rho)
                - 2.0 * phi_resonant(x, z, t, k, omega, p0, rho)
                + phi_resonant(x - eps2, z, t, k, omega, p0, rho)
            ) / (eps2**2)
            phi_zz = (
                phi_resonant(x, z + eps2, t, k, omega, p0, rho)
                - 2.0 * phi_resonant(x, z, t, k, omega, p0, rho)
                + phi_resonant(x, z - eps2, t, k, omega, p0, rho)
            ) / (eps2**2)
            max_res_lap = max(max_res_lap, abs(phi_xx + phi_zz))

        for (x, t) in [(0.2, 1.5), (1.8, 3.3), (-0.7, 5.0)]:
            h_t = (h_resonant(x, t + eps1, k, omega, p0, rho) - h_resonant(x, t - eps1, k, omega, p0, rho)) / (2.0 * eps1)
            phi_z = (
                3.0 * phi_resonant(x, 0.0, t, k, omega, p0, rho)
                - 4.0 * phi_resonant(x, -eps1, t, k, omega, p0, rho)
                + phi_resonant(x, -2.0 * eps1, t, k, omega, p0, rho)
            ) / (2.0 * eps1)
            max_res_kbc = max(max_res_kbc, abs(h_t - phi_z))

            phi_t = (
                phi_resonant(x, 0.0, t + eps1, k, omega, p0, rho)
                - phi_resonant(x, 0.0, t - eps1, k, omega, p0, rho)
            ) / (2.0 * eps1)
            dbc_res = phi_t + g * h_resonant(x, t, k, omega, p0, rho) + (p0 / rho) * math.cos(k * x - omega * t)
            max_res_dbc = max(max_res_dbc, abs(dbc_res))

        # Check wavelength-averaged power input < -p_excess * h_t > > 0 for t > 0
        t0 = 3.0
        N = 400
        lam = 2.0 * math.pi / k
        power_sum = 0.0
        for j in range(N):
            xj = j * lam / N
            p_ex = p0 * math.cos(k * xj - omega * t0)
            h_t = (h_resonant(xj, t0 + eps1, k, omega, p0, rho) - h_resonant(xj, t0 - eps1, k, omega, p0, rho)) / (2.0 * eps1)
            power_sum += -p_ex * h_t
        avg_power = power_sum / N
        expected_power = (k * p0**2 * t0) / (4.0 * rho)  # independent of sign of omega!
        assert abs(avg_power - expected_power) < 1e-7, f"Power mismatch: {avg_power} vs {expected_power}"
        assert avg_power > 0.0
    print(f"Resonant max Laplace residual:      {max_res_lap:.3e}")
    print(f"Resonant max KBC residual:          {max_res_kbc:.3e}")
    print(f"Resonant max DBC residual:          {max_res_dbc:.3e}")
    assert max_res_lap < 1e-8
    assert max_res_kbc < 1e-8
    assert max_res_dbc < 1e-8
    print("Resonant secular solution (PDE, KBC, DBC, positive mean power input): PASSED")


def test_dimensions():
    # Exponent tuples (M, L, T)
    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def mul(a, n):
        return tuple(x * n for x in a)

    dim_p0 = (1, -1, -2)
    dim_rho = (1, -3, 0)
    dim_k = (0, -1, 0)
    dim_omega = (0, 0, -1)
    dim_g = (0, 1, -2)
    dim_x = (0, 1, 0)
    dim_t = (0, 0, 1)

    assert add(dim_k, dim_x) == (0, 0, 0)
    assert add(dim_omega, dim_t) == (0, 0, 0)
    assert mul(dim_omega, 2) == add(dim_g, dim_k)
    dim_denom = add(dim_rho, mul(dim_omega, 2))
    dim_phi = sub(add(dim_omega, dim_p0), dim_denom)
    dim_h = sub(add(dim_k, dim_p0), dim_denom)
    assert dim_phi == (0, 2, -1), f"Wrong [phi]: {dim_phi}"
    assert dim_h == (0, 1, 0), f"Wrong [h]: {dim_h}"
    print(f"Dimensional check PASSED: [phi]={dim_phi} (L^2 T^-1), [h]={dim_h} (L)")


if __name__ == "__main__":
    test_nonresonant_pde_and_bcs()
    test_limiting_cases()
    test_resonant_solution()
    test_dimensions()
    print("ALL CHECKS PASSED")
