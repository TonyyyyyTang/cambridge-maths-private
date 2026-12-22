"""Independent verification for IB/2004/P1/q20C (surface gravity waves on uniform current)."""

import cmath
import math


def test_linear_solution_and_pdes():
    """Verify Laplace's equation and all three linearized BCs via finite differences."""
    g = 9.81
    h = 1.7
    U = 2.3
    a = 0.05
    eps1 = 1e-6
    eps2 = 1e-4

    test_cases = [
        (1.4, +1),
        (1.4, -1),
        (-0.85, +1),
        (-0.85, -1),
        (0.25, +1),
        (4.5, -1),
    ]

    for k, branch in test_cases:
        omega_intrinsic = branch * math.sqrt(g * k * math.tanh(k * h))
        omega = k * U + omega_intrinsic

        # Check dispersion relation directly
        lhs = (omega - k * U) ** 2
        rhs = g * k * math.tanh(k * h)
        assert abs(lhs - rhs) < 1e-12, f"Dispersion mismatch: {lhs} vs {rhs}"

        # Amplitude A from kinematic and dynamic BCs must agree
        A_kin = 1j * (omega - k * U) * a / (k * math.sinh(k * h))
        A_dyn = 1j * g * a / ((omega - k * U) * math.cosh(k * h))
        assert abs(A_kin - A_dyn) < 1e-12, f"A mismatch: {A_kin} vs {A_dyn}"
        A = A_kin

        def eta_real(x, t):
            return (a * cmath.exp(1j * (omega * t - k * x))).real

        def phi_real(x, y, t):
            return (A * math.cosh(k * (y + h)) * cmath.exp(1j * (omega * t - k * x))).real

        # 1. Check Laplace equation at several interior points
        for x, y, t in [(0.3, -0.4, 0.7), (1.9, -1.2, 2.1), (-0.7, -0.05, 0.2)]:
            phi_xx = (phi_real(x + eps2, y, t) - 2 * phi_real(x, y, t) + phi_real(x - eps2, y, t)) / eps2**2
            phi_yy = (phi_real(x, y + eps2, t) - 2 * phi_real(x, y, t) + phi_real(x, y - eps2, t)) / eps2**2
            scale = max(abs(phi_xx), abs(phi_yy), 1.0)
            assert abs(phi_xx + phi_yy) / scale < 1e-7, f"Laplace residual too large: {phi_xx + phi_yy}"

        # 2. Check bottom BC phi_y = 0 on y = -h
        for x, t in [(0.3, 0.7), (1.9, 2.1), (-2.4, 0.0)]:
            phi_y_bot = (phi_real(x, -h + eps1, t) - phi_real(x, -h - eps1, t)) / (2 * eps1)
            assert abs(phi_y_bot) < 1e-9, f"Bottom BC residual: {phi_y_bot}"

        # 3. Check linearized kinematic and dynamic BCs on y = 0
        for x, t in [(0.3, 0.7), (1.9, 2.1), (-1.1, 3.3)]:
            eta_t = (eta_real(x, t + eps1) - eta_real(x, t - eps1)) / (2 * eps1)
            eta_x = (eta_real(x + eps1, t) - eta_real(x - eps1, t)) / (2 * eps1)
            phi_y0 = (phi_real(x, eps1, t) - phi_real(x, -eps1, t)) / (2 * eps1)
            kin_res = eta_t + U * eta_x - phi_y0
            assert abs(kin_res) < 1e-7, f"Linearized kinematic BC residual: {kin_res}"

            phi_t0 = (phi_real(x, 0.0, t + eps1) - phi_real(x, 0.0, t - eps1)) / (2 * eps1)
            phi_x0 = (phi_real(x + eps1, 0.0, t) - phi_real(x - eps1, 0.0, t)) / (2 * eps1)
            dyn_res = phi_t0 + U * phi_x0 + g * eta_real(x, t)
            assert abs(dyn_res) < 1e-7, f"Linearized dynamic BC residual: {dyn_res}"


def test_nonlinear_bc_linearization_order():
    """Check that linear solution satisfies full nonlinear BCs at y = eta(x,t) up to O(a^2)."""
    g = 9.81
    h = 1.5
    U = 1.8
    k = 1.2
    omega = k * U + math.sqrt(g * k * math.tanh(k * h))

    def nonlinear_residuals(a_amp, x, t):
        A = 1j * (omega - k * U) * a_amp / (k * math.sinh(k * h))
        phase = cmath.exp(1j * (omega * t - k * x))
        eta = (a_amp * phase).real
        eta_t = (1j * omega * a_amp * phase).real
        eta_x = (-1j * k * a_amp * phase).real

        # Analytic derivatives of phi at y = eta(x,t)
        ch = math.cosh(k * (eta + h))
        sh = math.sinh(k * (eta + h))
        phi_t = (1j * omega * A * ch * phase).real
        phi_x = (-1j * k * A * ch * phase).real
        phi_y = (k * A * sh * phase).real

        # Full nonlinear kinematic BC: eta_t + (U + phi_x) eta_x - phi_y = 0 at y = eta
        r_kin = eta_t + (U + phi_x) * eta_x - phi_y
        # Full nonlinear dynamic BC: phi_t + U phi_x + 0.5*(phi_x^2 + phi_y^2) + g*eta = 0 at y = eta
        r_dyn = phi_t + U * phi_x + 0.5 * (phi_x**2 + phi_y**2) + g * eta
        return abs(r_kin), abs(r_dyn)

    x0, t0 = 0.45, 0.82
    r1_kin, r1_dyn = nonlinear_residuals(1e-3, x0, t0)
    r2_kin, r2_dyn = nonlinear_residuals(1e-4, x0, t0)
    r3_kin, r3_dyn = nonlinear_residuals(1e-5, x0, t0)

    # Ratios for 10x amplitude reduction should approach 100 (O(a^2) truncation error)
    assert 98.0 < r1_kin / r2_kin < 102.0, f"Kinematic scaling not O(a^2): {r1_kin / r2_kin}"
    assert 98.0 < r1_dyn / r2_dyn < 102.0, f"Dynamic scaling not O(a^2): {r1_dyn / r2_dyn}"
    assert 99.8 < r2_kin / r3_kin < 100.2, f"Kinematic scaling not O(a^2): {r2_kin / r3_kin}"
    assert 99.8 < r2_dyn / r3_dyn < 100.2, f"Dynamic scaling not O(a^2): {r2_dyn / r3_dyn}"


def test_galilean_invariance_and_limits():
    """Check Galilean Doppler shift and shallow/deep water limits."""
    g = 9.81
    h = 2.0
    U = 1.5

    # Shallow water limit: kh << 1 => (omega - kU)^2 ~ g h k^2
    k_shallow = 1e-4
    rhs_shallow = g * k_shallow * math.tanh(k_shallow * h)
    approx_shallow = g * h * k_shallow**2
    assert abs(rhs_shallow / approx_shallow - 1.0) < 1e-7

    # Deep water limit: kh >> 1 => (omega - kU)^2 ~ g |k|
    k_deep = 20.0
    rhs_deep = g * k_deep * math.tanh(k_deep * h)
    approx_deep = g * k_deep
    assert abs(rhs_deep / approx_deep - 1.0) < 1e-12

    # Evenness in k: k*tanh(k*h) = (-k)*tanh(-k*h) > 0
    for k in [0.1, 0.7, 3.2]:
        assert abs(k * math.tanh(k * h) - (-k) * math.tanh(-k * h)) < 1e-15
        assert k * math.tanh(k * h) > 0.0

    # Stationary wave condition omega = 0 => U^2 = (g/k) tanh(kh) exists iff U^2 < g h
    c0_sq = g * h
    assert U**2 < c0_sq
    # Solve (g/k)*tanh(k*h) = U^2 by bisection
    lo, hi = 1e-6, 100.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        val = (g / mid) * math.tanh(mid * h) - U**2
        if val > 0:
            lo = mid
        else:
            hi = mid
    k_stat = 0.5 * (lo + hi)
    assert abs((0.0 - k_stat * U) ** 2 - g * k_stat * math.tanh(k_stat * h)) < 1e-12


if __name__ == "__main__":
    test_linear_solution_and_pdes()
    test_nonlinear_bc_linearization_order()
    test_galilean_invariance_and_limits()
    print("ALL CHECKS PASSED for IB/2004/P1/q20C")
