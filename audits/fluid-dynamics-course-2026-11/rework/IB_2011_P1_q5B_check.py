#!/usr/bin/env python3
"""Independent verification script for IB/2011/P1/q5B (stdlib only)."""

from fractions import Fraction
import math


def phi_spatial(x, y, z, m, n, L, C=1.0):
    gamma = math.sqrt(m * m + n * n)
    return C * math.cos(m * x / L) * math.cos(n * y / L) * math.exp(gamma * z / L)


def phi_full(x, y, z, t, m, n, L, g, C=1.0):
    gamma = math.sqrt(m * m + n * n)
    omega = math.sqrt(gamma * g / L)
    return phi_spatial(x, y, z, m, n, L, C) * math.cos(omega * t)


def main():
    # 1. Verify dimensional analysis exponents: [omega] = T^-1 = L^a * (L T^-2)^b * (M L^-3)^d
    # M: d = 0; T: -2b = -1 => b = 1/2; L: a + b - 3d = 0 => a = -1/2
    delta = Fraction(0, 1)
    beta = Fraction(1, 2)
    alpha = 3 * delta - beta
    assert delta == 0 and alpha == Fraction(-1, 2) and beta == Fraction(1, 2)
    assert alpha + beta - 3 * delta == 0  # L exponent
    assert -2 * beta == -1  # T exponent

    # 2. Verify PDE (Laplace), wall BCs (cos vs sin), free-surface BC, and deep-water approximation
    L = 1.7
    g = 9.81
    C = 2.3
    h = 1e-5
    ht = 1e-5

    valid_modes = [(m, n) for m in range(4) for n in range(4) if 1 <= m * m + n * n <= 10]
    max_laplace_err = 0.0
    max_wall_bc_err = 0.0
    max_fs_bc_err = 0.0
    max_finite_H_diff = 0.0

    for m, n in valid_modes:
        gamma = math.sqrt(m * m + n * n)

        # Laplace's equation at an interior test point
        x0, y0, z0 = 0.37 * math.pi * L, 0.61 * math.pi * L, -0.45 * L
        f0 = phi_spatial(x0, y0, z0, m, n, L, C)
        fxx = (phi_spatial(x0 + h, y0, z0, m, n, L, C) - 2 * f0 + phi_spatial(x0 - h, y0, z0, m, n, L, C)) / (h * h)
        fyy = (phi_spatial(x0, y0 + h, z0, m, n, L, C) - 2 * f0 + phi_spatial(x0, y0 - h, z0, m, n, L, C)) / (h * h)
        fzz = (phi_spatial(x0, y0, z0 + h, m, n, L, C) - 2 * f0 + phi_spatial(x0, y0, z0 - h, m, n, L, C)) / (h * h)
        max_laplace_err = max(max_laplace_err, abs(fxx + fyy + fzz))

        # Impermeability BCs on all 4 vertical walls: dphi/dx = 0 at x=0, pi*L; dphi/dy = 0 at y=0, pi*L
        for xw in [0.0, math.pi * L]:
            dphi_dx = (phi_spatial(xw + h, y0, z0, m, n, L, C) - phi_spatial(xw - h, y0, z0, m, n, L, C)) / (2 * h)
            max_wall_bc_err = max(max_wall_bc_err, abs(dphi_dx))
        for yw in [0.0, math.pi * L]:
            dphi_dy = (phi_spatial(x0, yw + h, z0, m, n, L, C) - phi_spatial(x0, yw - h, z0, m, n, L, C)) / (2 * h)
            max_wall_bc_err = max(max_wall_bc_err, abs(dphi_dy))

        # Confirm sine fails wall BC at x = 0 when m > 0
        if m > 0:
            sin_dphi_dx_at_0 = C * (m / L) * math.cos(0.0) * math.cos(n * y0 / L) * math.exp(gamma * z0 / L)
            assert abs(sin_dphi_dx_at_0) > 1e-6

        # Linearised free-surface BC at z = 0: phi_tt + g * phi_z = 0
        t0 = 0.53
        ft0 = phi_full(x0, y0, 0.0, t0, m, n, L, g, C)
        ftt = (phi_full(x0, y0, 0.0, t0 + ht, m, n, L, g, C) - 2 * ft0 + phi_full(x0, y0, 0.0, t0 - ht, m, n, L, g, C)) / (ht * ht)
        fz = (phi_full(x0, y0, h, t0, m, n, L, g, C) - phi_full(x0, y0, -h, t0, m, n, L, g, C)) / (2 * h)
        max_fs_bc_err = max(max_fs_bc_err, abs(ftt + g * fz))

        # Finite-depth vs deep-water profile for H = 20*L
        H = 20.0 * L
        exact_finite_H = math.cosh(gamma * (z0 + H) / L) / math.cosh(gamma * H / L)
        deep_approx = math.exp(gamma * z0 / L)
        max_finite_H_diff = max(max_finite_H_diff, abs(exact_finite_H - deep_approx))

    assert max_laplace_err < 1e-5, f"Laplace error too large: {max_laplace_err}"
    assert max_wall_bc_err < 1e-9, f"Wall BC error too large: {max_wall_bc_err}"
    assert max_fs_bc_err < 1e-4, f"Free-surface BC error too large: {max_fs_bc_err}"
    assert max_finite_H_diff < 1e-12

    # 3. Exhaustive enumeration over ALL integers m, n in [-10, 10] & deduplication by function values
    probe_pts = [(0.19 * L, 0.73 * L, -0.2 * L), (1.11 * L, 0.41 * L, -0.5 * L), (2.5 * L, 1.9 * L, -0.1 * L)]
    distinct_by_g2 = {k: [] for k in range(1, 11)}

    for m in range(-10, 11):
        for n in range(-10, 11):
            g2 = m * m + n * n
            if 1 <= g2 <= 10:
                sig = tuple(phi_spatial(x, y, z, m, n, L, 1.0) for (x, y, z) in probe_pts)
                # Check if identical to an already recorded mode for this g2
                is_dup = False
                for _, prev_sig in distinct_by_g2[g2]:
                    if max(abs(a - b) for a, b in zip(sig, prev_sig)) < 1e-12:
                        is_dup = True
                        break
                if not is_dup:
                    distinct_by_g2[g2].append(((abs(m), abs(n)), sig))

    expected_counts = {
        1: 2,
        2: 1,
        3: 0,
        4: 2,
        5: 2,
        6: 0,
        7: 0,
        8: 1,
        9: 2,
        10: 2,
    }
    for g2, exp_cnt in expected_counts.items():
        actual_cnt = len(distinct_by_g2[g2])
        assert actual_cnt == exp_cnt, f"gamma^2={g2}: got {actual_cnt}, expected {exp_cnt}"

    # Verify orthogonality (hence linear independence) of degenerate modes for each multiplicity-2 gamma^2
    Nquad = 200
    max_inner_prod = 0.0
    for g2, entries in distinct_by_g2.items():
        if len(entries) == 2:
            (m1, n1), (m2, n2) = entries[0][0], entries[1][0]
            # Midpoint rule on [0, pi*L]^2
            dx = math.pi * L / Nquad
            inner = 0.0
            for i in range(Nquad):
                x = (i + 0.5) * dx
                cx1 = math.cos(m1 * x / L)
                cx2 = math.cos(m2 * x / L)
                for j in range(Nquad):
                    y = (j + 0.5) * dx
                    inner += cx1 * math.cos(n1 * y / L) * cx2 * math.cos(n2 * y / L) * dx * dx
            max_inner_prod = max(max_inner_prod, abs(inner))

    assert max_inner_prod < 1e-12, f"Degenerate modes not orthogonal: {max_inner_prod}"

    possible_g2 = [g2 for g2 in range(1, 11) if expected_counts[g2] > 0]
    print("IB/2011/P1/q5B verification PASSED:")
    print(f"  dimensional exponents (L, g, rho) = ({alpha}, {beta}, {delta})")
    print(f"  max Laplace residual              = {max_laplace_err:.3e}")
    print(f"  max wall impermeability residual  = {max_wall_bc_err:.3e}")
    print(f"  max free-surface BC residual      = {max_fs_bc_err:.3e}")
    print(f"  max finite-H vs deep-water diff   = {max_finite_H_diff:.3e}")
    print(f"  max inner product of degenerate modes = {max_inner_prod:.3e}")
    print(f"  possible gamma^2 in [1..10]       = {possible_g2}")
    for g2 in possible_g2:
        pairs = sorted(e[0] for e in distinct_by_g2[g2])
        print(f"    gamma^2 = {g2:2d}: {len(pairs)} distinct solution(s), (m, n) = {pairs}")


if __name__ == "__main__":
    main()
