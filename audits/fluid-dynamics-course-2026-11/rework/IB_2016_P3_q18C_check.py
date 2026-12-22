"""Verification script for IB/2016/P3/q18C (two-layer internal gravity waves)."""
import cmath
import math


def omega_sq_coth(k, rho1, rho2, h1, h2, g):
    coth1 = math.cosh(k * h1) / math.sinh(k * h1)
    coth2 = math.cosh(k * h2) / math.sinh(k * h2)
    return (rho2 - rho1) * g * k / (rho1 * coth1 + rho2 * coth2)


def omega_sq_tanh(k, rho1, rho2, h1, h2, g):
    t1 = math.tanh(k * h1)
    t2 = math.tanh(k * h2)
    return (rho2 - rho1) * g * k * t1 * t2 / (rho1 * t2 + rho2 * t1)


def make_fields(k, rho1, rho2, h1, h2, g, eta0):
    w2 = omega_sq_coth(k, rho1, rho2, h1, h2, g)
    assert w2 > 0.0
    omega = math.sqrt(w2)
    A1 = 1j * omega * eta0 / (k * math.sinh(k * h1))
    A2 = -1j * omega * eta0 / (k * math.sinh(k * h2))

    def eta_real(x, t):
        return (eta0 * cmath.exp(1j * (k * x - omega * t))).real

    def phi1_real(x, y, t):
        return (A1 * math.cosh(k * (y - h1)) * cmath.exp(1j * (k * x - omega * t))).real

    def phi2_real(x, y, t):
        return (A2 * math.cosh(k * (y + h2)) * cmath.exp(1j * (k * x - omega * t))).real

    return omega, eta_real, phi1_real, phi2_real


def check_linear_system():
    rho1, rho2 = 1.0, 2.3
    h1, h2 = 0.7, 1.4
    g = 9.81
    eta0 = 1e-3
    eps = 1e-5

    for k in [0.6, 2.5, -1.3]:
        w2_a = omega_sq_coth(k, rho1, rho2, h1, h2, g)
        w2_b = omega_sq_tanh(k, rho1, rho2, h1, h2, g)
        assert abs(w2_a - w2_b) < 1e-13 * abs(w2_a)
        assert abs(w2_a - omega_sq_coth(-k, rho1, rho2, h1, h2, g)) < 1e-13 * abs(w2_a)

        omega, eta, phi1, phi2 = make_fields(k, rho1, rho2, h1, h2, g, eta0)

        # 1. Check Laplace equation in interior of each layer
        for x, t in [(0.4, 0.2), (1.7, 0.9)]:
            y1 = 0.4 * h1
            lap1 = (
                phi1(x + eps, y1, t) - 2 * phi1(x, y1, t) + phi1(x - eps, y1, t)
                + phi1(x, y1 + eps, t) - 2 * phi1(x, y1, t) + phi1(x, y1 - eps, t)
            ) / (eps * eps)
            assert abs(lap1) < 1e-6, f"Laplace phi1 residual {lap1}"

            y2 = -0.5 * h2
            lap2 = (
                phi2(x + eps, y2, t) - 2 * phi2(x, y2, t) + phi2(x - eps, y2, t)
                + phi2(x, y2 + eps, t) - 2 * phi2(x, y2, t) + phi2(x, y2 - eps, t)
            ) / (eps * eps)
            assert abs(lap2) < 1e-6, f"Laplace phi2 residual {lap2}"

            # 2. Rigid-wall impermeability BCs
            dphi1_dy_top = (phi1(x, h1 + eps, t) - phi1(x, h1 - eps, t)) / (2 * eps)
            dphi2_dy_bot = (phi2(x, -h2 + eps, t) - phi2(x, -h2 - eps, t)) / (2 * eps)
            assert abs(dphi1_dy_top) < 1e-10
            assert abs(dphi2_dy_bot) < 1e-10

            # 3. Linearised kinematic BCs at y = 0
            deta_dt = (eta(x, t + eps) - eta(x, t - eps)) / (2 * eps)
            dphi1_dy_0 = (phi1(x, eps, t) - phi1(x, -eps, t)) / (2 * eps)
            dphi2_dy_0 = (phi2(x, eps, t) - phi2(x, -eps, t)) / (2 * eps)
            assert abs(dphi1_dy_0 - deta_dt) < 1e-9
            assert abs(dphi2_dy_0 - deta_dt) < 1e-9

            # 4. Linearised dynamic BC at y = 0
            dphi1_dt_0 = (phi1(x, 0.0, t + eps) - phi1(x, 0.0, t - eps)) / (2 * eps)
            dphi2_dt_0 = (phi2(x, 0.0, t + eps) - phi2(x, 0.0, t - eps)) / (2 * eps)
            dyn_res = (
                rho1 * dphi1_dt_0 - rho2 * dphi2_dt_0 - (rho2 - rho1) * g * eta(x, t)
            )
            assert abs(dyn_res) < 1e-8, f"Dynamic BC residual {dyn_res}"

    print("[PASS] Laplace equations, rigid-wall BCs, linearised kinematic & dynamic BCs verified.")


def check_nonlinear_consistency():
    """Verify full nonlinear BCs at y = eta(x,t) have O(eta0^2) residuals."""
    rho1, rho2 = 1.0, 1.8
    h1, h2 = 0.8, 1.1
    g = 9.81
    k = 1.4
    x, t = 0.53, 0.27
    eps = 1e-6

    def nonlinear_residuals(eta0):
        _, eta, phi1, phi2 = make_fields(k, rho1, rho2, h1, h2, g, eta0)
        y = eta(x, t)
        deta_dt = (eta(x, t + eps) - eta(x, t - eps)) / (2 * eps)
        deta_dx = (eta(x + eps, t) - eta(x - eps, t)) / (2 * eps)

        def derivs(phi):
            px = (phi(x + eps, y, t) - phi(x - eps, y, t)) / (2 * eps)
            py = (phi(x, y + eps, t) - phi(x, y - eps, t)) / (2 * eps)
            pt = (phi(x, y, t + eps) - phi(x, y, t - eps)) / (2 * eps)
            return px, py, pt

        p1x, p1y, p1t = derivs(phi1)
        p2x, p2y, p2t = derivs(phi2)

        kin1 = deta_dt + p1x * deta_dx - p1y
        kin2 = deta_dt + p2x * deta_dx - p2y
        dyn = (
            rho1 * (p1t + 0.5 * (p1x * p1x + p1y * p1y) + g * y)
            - rho2 * (p2t + 0.5 * (p2x * p2x + p2y * p2y) + g * y)
        )
        return abs(kin1), abs(kin2), abs(dyn)

    r_big = nonlinear_residuals(1e-2)
    r_small = nonlinear_residuals(1e-3)
    # Scaling by 1/10 in eta0 should reduce O(eta0^2) residuals by ~100
    for rb, rs, name in zip(r_big, r_small, ["kin1", "kin2", "dyn"]):
        ratio = rb / rs
        assert 95.0 < ratio < 105.0, f"{name} scaling ratio {ratio} != 100"
    print(f"[PASS] Full nonlinear BC residuals scale strictly as O(eta0^2): ratios {[round(a/b, 2) for a, b in zip(r_big, r_small)]}")


def check_limits():
    g = 9.81
    rho1, rho2 = 1.0, 2.5
    h1, h2 = 0.9, 1.3

    # 1. Free-surface limit rho1 -> 0
    k = 1.7
    w2_free = omega_sq_coth(k, 1e-12, rho2, h1, h2, g)
    assert abs(w2_free - g * k * math.tanh(k * h2)) < 1e-9

    # 2. Deep-fluid limit k*h1, k*h2 >> 1
    k_deep = 40.0
    w2_deep = omega_sq_coth(k_deep, rho1, rho2, h1, h2, g)
    expected_deep = ((rho2 - rho1) / (rho2 + rho1)) * g * k_deep
    assert abs(w2_deep - expected_deep) / expected_deep < 1e-12

    # 3. Shallow-fluid limit k*h1, k*h2 << 1
    k_shal = 1e-4
    w2_shal = omega_sq_coth(k_shal, rho1, rho2, h1, h2, g)
    c2_shal = (rho2 - rho1) * g * h1 * h2 / (rho1 * h2 + rho2 * h1)
    assert abs(w2_shal / (k_shal ** 2) - c2_shal) / c2_shal < 1e-7

    print("[PASS] Free-surface, deep-fluid, and shallow-fluid limits verified.")


if __name__ == "__main__":
    check_linear_system()
    check_nonlinear_consistency()
    check_limits()
    print("ALL CHECKS PASSED FOR IB/2016/P3/q18C")
