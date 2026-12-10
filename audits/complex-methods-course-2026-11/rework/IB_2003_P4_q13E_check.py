"""Independent verification for IB/2003/P4/q13E (Further Analysis / Complex Methods)."""

import cmath
import math


def p(z):
    return z**5 + z


def dp(z):
    return 5 * z**4 + 1


def winding_number_unit_circle(func, dfunc, target, n=4096):
    """Numerical (1/(2*pi*i)) oint_{|z|=1} func'(z)/(func(z) - target) dz."""
    total = 0j
    dtheta = 2.0 * math.pi / n
    for k in range(n):
        th = k * dtheta
        z = cmath.exp(1j * th)
        dz = 1j * z * dtheta
        total += (dfunc(z) / (func(z) - target)) * dz
    return total / (2j * math.pi)


def durand_kerner_roots_p_minus_t(t, max_iter=500, tol=1e-14):
    """Find all 5 complex roots of z^5 + z - t = 0 via Durand-Kerner iteration."""
    # Asymmetric starting guesses on a circle of radius 1.3
    roots = [1.3 * cmath.exp(1j * (2.0 * math.pi * k / 5.0 + 0.17)) for k in range(5)]
    for _ in range(max_iter):
        max_step = 0.0
        new_roots = list(roots)
        for i in range(5):
            zi = roots[i]
            val = zi**5 + zi - t
            denom = 1.0 + 0j
            for j in range(5):
                if j != i:
                    denom *= (zi - roots[j])
            step = val / denom
            new_roots[i] = zi - step
            if abs(step) > max_step:
                max_step = abs(step)
        roots = new_roots
        if max_step < tol:
            break
    # Verify all roots accurately satisfy the polynomial
    for z in roots:
        assert abs(p(z) - t) < 1e-11, f"Root {z} inaccurate for t={t}: residual={abs(p(z) - t)}"
    # Verify all 5 roots are distinct (no multiple roots for real t)
    for i in range(5):
        for j in range(i + 1, 5):
            assert abs(roots[i] - roots[j]) > 1e-6, f"Unexpected near-multiple root for t={t}"
    return roots


def expected_count(t):
    """Predicted number of solutions to z^5 + z = t in |z| < 1."""
    at = abs(t)
    if at >= 2.0:
        return 0
    if at == 0.0 or at >= 1.0:
        return 1
    return 3


def test_argument_principle_meromorphic():
    """Verify Argument Principle I(g o gamma; 0) = Z - P on a meromorphic test function."""
    # Zeros inside |z|<1: z=0.3 (mult 2), z=-0.5i (mult 1) => Z = 3
    # Poles inside |z|<1: z=0.2i (mult 2) => P = 2; also pole outside at z=2.5 (ignored)
    # Expected Z - P = 1
    g = lambda z: ((z - 0.3) ** 2 * (z + 0.5j)) / ((z - 0.2j) ** 2 * (z - 2.5))
    # Logarithmic derivative g'/g directly
    log_deriv = lambda z: 2.0 / (z - 0.3) + 1.0 / (z + 0.5j) - 2.0 / (z - 0.2j) - 1.0 / (z - 2.5)
    n = 2048
    dtheta = 2.0 * math.pi / n
    total_int = 0j
    total_winding = 0j
    for k in range(n):
        th = k * dtheta
        z = cmath.exp(1j * th)
        dz = 1j * z * dtheta
        total_int += log_deriv(z) * dz
        # Check g o gamma winding via finite difference of g along unit circle
        z_next = cmath.exp(1j * (th + dtheta))
        total_winding += cmath.log(g(z_next) / g(z))
    val_int = total_int / (2j * math.pi)
    val_wind = total_winding / (2j * math.pi)
    assert abs(val_int - 1.0) < 1e-12
    assert abs(val_wind - 1.0) < 1e-12
    print("PASS: Argument Principle verified on meromorphic test function (Z=3, P=2, I=1)")


def test_part_b_and_c_crossings():
    """Verify all 10 crossings of the real axis by p(e^{i*theta}) and their signs."""
    expected_crossings = [
        (0.0, 2.0, +1),
        (math.pi / 4, 0.0, -1),
        (math.pi / 3, 1.0, +1),
        (2 * math.pi / 3, -1.0, -1),
        (3 * math.pi / 4, 0.0, +1),
        (math.pi, -2.0, -1),
        (5 * math.pi / 4, 0.0, +1),
        (4 * math.pi / 3, -1.0, -1),
        (5 * math.pi / 3, 1.0, +1),
        (7 * math.pi / 4, 0.0, -1),
    ]

    for th, exp_re, exp_dir in expected_crossings:
        val = p(cmath.exp(1j * th))
        assert abs(val.imag) < 1e-14, f"Im(p) != 0 at theta={th}"
        assert abs(val.real - exp_re) < 1e-14, f"Re(p) mismatch at theta={th}: {val.real} vs {exp_re}"
        # Also check polar form p(e^{i*theta}) = 2 cos(2*theta) e^{3i*theta}
        polar_val = 2.0 * math.cos(2.0 * th) * cmath.exp(3j * th)
        assert abs(val - polar_val) < 1e-14
        # Check crossing direction: d/dtheta Im(p(e^{i*theta})) = 5 cos(5*theta) + cos(theta)
        d_im = 5.0 * math.cos(5.0 * th) + math.cos(th)
        assert d_im * exp_dir > 0, f"Crossing direction mismatch at theta={th}: d_im={d_im}"

    # Verify via fine grid sign-change scan that there are EXACTLY 10 crossings in [0, 2*pi)
    grid_n = 20000
    crossings_found = 0
    for k in range(grid_n):
        th1 = (k + 0.12345) * 2.0 * math.pi / grid_n
        th2 = (k + 1.12345) * 2.0 * math.pi / grid_n
        im1 = p(cmath.exp(1j * th1)).imag
        im2 = p(cmath.exp(1j * th2)).imag
        if im1 * im2 < 0:
            crossings_found += 1
    assert crossings_found == 10, f"Expected 10 crossings, found {crossings_found}"

    # Verify key imaginary-axis crossings and extrema
    assert abs(p(cmath.exp(1j * math.pi / 6)) - 1j) < 1e-14
    assert abs(p(cmath.exp(1j * math.pi / 2)) - 2j) < 1e-14
    assert abs(p(cmath.exp(1j * 5 * math.pi / 6)) - 1j) < 1e-14
    assert abs(p(cmath.exp(1j * 3 * math.pi / 2)) - (-2j)) < 1e-14

    print("PASS: All 10 real-axis crossings, real parts, polar formula, and crossing directions verified")


def test_part_d_root_counts():
    """Verify root count in |z| < 1 for open intervals (winding number + roots) and all 5 boundary values."""
    # Open-interval test points (avoiding {-2, -1, 0, 1, 2})
    open_ts = [-3.0, -2.1, -1.9, -1.5, -1.05, -0.95, -0.5, -0.05, 0.05, 0.5, 0.95, 1.05, 1.5, 1.9, 2.1, 3.0]
    for t in open_ts:
        exp_n = expected_count(t)
        wn = winding_number_unit_circle(p, dp, t, n=4096)
        assert abs(wn - exp_n) < 1e-9, f"Winding number mismatch at t={t}: {wn} vs {exp_n}"

        roots = durand_kerner_roots_p_minus_t(t)
        inside = [z for z in roots if abs(z) < 1.0 - 1e-9]
        on_circle = [z for z in roots if abs(abs(z) - 1.0) <= 1e-9]
        assert len(on_circle) == 0, f"Unexpected unit-circle root at t={t}"
        assert len(inside) == exp_n, f"Root count mismatch at t={t}: {len(inside)} vs {exp_n}"

    # Boundary values t in {-2, -1, 0, 1, 2}
    boundary_expected = {
        -2.0: (0, 1, 4),  # (inside, on |z|=1, outside)
        -1.0: (1, 2, 2),
        0.0: (1, 4, 0),
        1.0: (1, 2, 2),
        2.0: (0, 1, 4),
    }
    for t, (exp_in, exp_on, exp_out) in boundary_expected.items():
        roots = durand_kerner_roots_p_minus_t(t)
        n_in = sum(1 for z in roots if abs(z) < 1.0 - 1e-8)
        n_on = sum(1 for z in roots if abs(abs(z) - 1.0) <= 1e-8)
        n_out = sum(1 for z in roots if abs(z) > 1.0 + 1e-8)
        assert (n_in, n_on, n_out) == (exp_in, exp_on, exp_out), (
            f"Boundary t={t} mismatch: got {(n_in, n_on, n_out)}, expected {(exp_in, exp_on, exp_out)}"
        )
        assert n_in == expected_count(t)

    # Check exact factorization at t = 1: z^5 + z - 1 = (z^2 - z + 1)(z^3 + z^2 - 1)
    for z in [0.3 + 0.7j, -1.1 + 0.2j, 2.0 - 0.5j]:
        lhs = z**5 + z - 1
        rhs = (z**2 - z + 1) * (z**3 + z**2 - 1)
        assert abs(lhs - rhs) < 1e-13

    print("PASS: Root counts in |z|<1 verified for all open intervals and all 5 boundary values t in {-2,-1,0,1,2}")


if __name__ == "__main__":
    test_argument_principle_meromorphic()
    test_part_b_and_c_crossings()
    test_part_d_root_counts()
    print("ALL CHECKS PASSED")
